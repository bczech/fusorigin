#!/usr/bin/env bash
#SBATCH --job-name=lrf_ont
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# ONT tumour/normal WGS streamed from ENA (first N reads) around fusion calls, then fusion provenance (05).
# Optional RNA=SRR (MAS-Iso-seq) builds pbfusion + ctat-LR-fusion calls first.
# Usage: sbatch --export=ALL,LINE=HCC1187,RNA=SRR28000139,T_URL=...,N_URL=...,T_READS=15000000,N_READS=8000000 scripts/36_ont_line.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
: "${LINE:?}" "${T_URL:?}" "${N_URL:?}" "${T_READS:=15000000}" "${N_READS:=8000000}"
T=$SLURM_CPUS_PER_TASK
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
GL=$PROJ/refs/ctat/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir
CT=$PROJ/software/ctat-lr-fusion/CTAT-LR-fusion-v1.7.1/ctat-LR-fusion
W=work/lines/$LINE
O=$W/ont
SRA=work/sra_tmp
mkdir -p "$W/v2" "$W/ctat" "$O" "$SRA" results/lines_ont

conda activate "$PROJ/envs/longread"
if [[ -n ${RNA:-} && ! -s $W/rna.pb.bam ]]; then
  prefetch --max-size 80G -O "$SRA" "$RNA"
  fasterq-dump --size-check off --threads 16 --temp "$SRA" -O "$SRA" "$SRA/$RNA"
  awk 'NR % 4 == 1 {split(substr($1, 2), a, "."); print "@m84000_240101_000000_s3/" a[2] "/ccs"; next} {print}' "$SRA/$RNA"*.fastq > "$SRA/rna_$LINE.fastq"
  rm -rf "$SRA/$RNA" "$SRA/$RNA"*.fastq
  pbmm2 align --preset ISOSEQ --sort -j "$T" --sample "$LINE" work/GRCh38.isoseq.mmi "$SRA/rna_$LINE.fastq" "$W/rna.pb.bam"
  samtools index "$W/rna.pb.bam"
  rm -f "$SRA/rna_$LINE.fastq"
fi
if [[ ! -s $W/v2/fusions.tsv ]]; then
  [[ -s $W/$LINE.breakpoints.groups.bed ]] || pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix "$W/$LINE" -t "$T" "$W/rna.pb.bam"
  python scripts/02_regions.py "$W/$LINE.breakpoints.groups.bed" "$W/v2/" 500000
  samtools view -b -N "$W/v2/read_names.txt" -o "$W/v2/fusion_reads.bam" "$W/rna.pb.bam"
fi
PRED=$W/ctat/out/fusion_intermediates_dir/LR-FI.mm2.fusion_transcripts.breakpoint_info.tsv.w_LR_FFPM.wAnnot.post_blast_and_promiscuity_filter.filt_by_min_reads.filt_by_min_dom_iso_frac
if [[ ! -s $W/ctat/fusions.tsv ]]; then
  if [[ ! -s $PRED ]]; then
    conda activate "$PROJ/envs/ctatlr"
    samtools fastq -F 0x900 "$W/rna.pb.bam" > "$TMPDIR/rna.fq"
    "$CT" -T "$TMPDIR/rna.fq" --genome_lib_dir "$GL" --CPU "$T" -o "$W/ctat/out" || [[ -s $PRED ]]
    conda activate "$PROJ/envs/longread"
  fi
  python scripts/06_ctat_to_fusions.py "$PRED" "$W/ctat/" 500000 3
  samtools view -b -N "$W/ctat/read_names.txt" -o "$W/ctat/fusion_reads.bam" "$W/rna.pb.bam"
fi
cat "$W/v2/regions.bed" "$W/ctat/regions.bed" | sort -k1,1 -k2,2n \
  | awk 'BEGIN{OFS="\t"} $1 == c && $2 <= e {if ($3 > e) e = $3; next} {if (c != "") print c, s, e; c = $1; s = $2; e = $3} END {print c, s, e}' > "$O/regions.bed"
echo "ONT regions: $(wc -l < "$O/regions.bed") ($(awk '{s += $3 - $2} END {printf "%.0f", s / 1e6}' "$O/regions.bed") Mb)"

align() {  # url n_reads out max_bytes
  [[ -s $3.bai ]] && return 0
  local cut=(cat); (( $2 > 0 )) && cut=(head -n $(( $2 * 4 )))  # n_reads 0 = whole file, failures are fatal
  python scripts/ranged_stream.py "$1" "$4" 268435456 12 "$SRA" | gzip -dc | "${cut[@]}" \
    | minimap2 -ax map-ont -t $((T - 8)) -Y -R "@RG\tID:$LINE\tSM:$LINE" "$REF" - \
    | samtools view -u -L "$O/regions.bed" - \
    | samtools sort -@ 4 -m 2G -T "$SRA/sort_$LINE" -o "$3" -
  samtools index "$3"
}
(( ${T_READS:-0} > 0 )) && set +o pipefail  # head closes the download stream early by design
align "$T_URL" "$T_READS" "$O/tumour.bam" "${T_BYTES:-140e9}"
align "$N_URL" "$N_READS" "$O/normal.bam" "${N_BYTES:-80e9}"
for s in tumour normal; do
  n=$(samtools view -c -F 0x900 "$O/$s.bam")
  if (( n < 10000 )); then echo "too few $s reads ($n): download failed" >&2; rm -f "$O/$s.bam"*; exit 1; fi
done
set -o pipefail
echo "ONT tumour reads kept: $(samtools view -c -F 0x900 "$O/tumour.bam"); normal: $(samtools view -c -F 0x900 "$O/normal.bam")"

bcftools mpileup -f "$REF" -R "$O/regions.bed" -I -q 20 -Q 10 -a AD,DP --max-depth 3000 -Ou "$O/tumour.bam" \
  | python scripts/04_het_af.py | bgzip > "$O/het.vcf.gz"
tabix -f -p vcf "$O/het.vcf.gz"
whatshap phase --ignore-read-groups --reference "$REF" -o "$O/phased.vcf.gz" "$O/het.vcf.gz" "$O/tumour.bam"
tabix -f -p vcf "$O/phased.vcf.gz"
for src in v2 ctat; do
  for s in tumour normal; do
    python scripts/05_fusion_provenance.py "$W/$src/fusions.tsv" "$W/$src/fusion_reads.tsv" "$O/phased.vcf.gz" \
      "$W/$src/fusion_reads.bam" "$O/$s.bam" "$GTF" "results/lines_ont/${LINE}_${src}_${s}.tsv"
  done
done
echo "done $LINE"
