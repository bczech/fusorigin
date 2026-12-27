#!/usr/bin/env bash
#SBATCH --job-name=ctat_line
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# ctat-LR-fusion on one line's long-read RNA, then DNA around its calls and fusion provenance (05).
# CASTLE: --export=ALL,LINE=H2009,DNA=2009_Tumor_HiFi.GRCh38.sorted.bam ; SRA: --export=ALL,LINE=SKBR3,DNA_SRR=SRR41477744
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
: "${LINE:?}"
T=$SLURM_CPUS_PER_TASK
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
GL=$PROJ/refs/ctat/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir
CT=$PROJ/software/ctat-lr-fusion/CTAT-LR-fusion-v1.7.1/ctat-LR-fusion
BUCKET=https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/HiFi/pbmm2_grch38_bams
W=work/lines/$LINE
C=$W/ctat
mkdir -p "$C" results/lines_ctat

conda activate "$PROJ/envs/ctatlr"
# final filtered table before ctat's IGV/report step (which fails in v1.7.1 on our input)
PRED=$C/out/fusion_intermediates_dir/LR-FI.mm2.fusion_transcripts.breakpoint_info.tsv.w_LR_FFPM.wAnnot.post_blast_and_promiscuity_filter.filt_by_min_reads.filt_by_min_dom_iso_frac
if [[ ! -s $PRED ]]; then
  samtools fastq -F 0x900 "$W/rna.pb.bam" > "$TMPDIR/rna.fq"
  "$CT" -T "$TMPDIR/rna.fq" --genome_lib_dir "$GL" --CPU "$T" -o "$C/out" || [[ -s $PRED ]]
fi
conda activate "$PROJ/envs/longread"
python scripts/06_ctat_to_fusions.py "$PRED" "$C/" 500000 3
if [[ -s $C/dna.bam.bai && $C/regions.bed -nt $C/dna.bam.bai ]]; then
  samtools view -b -@ 4 -M -L "$C/regions.bed" -o "$C/dna.sub.bam" "$C/dna.bam"
  mv "$C/dna.sub.bam" "$C/dna.bam" && samtools index "$C/dna.bam"
fi

if [[ ! -s $C/dna.bam.bai ]]; then
  if [[ -n ${DNA_SRR:-} ]]; then
    SRA=work/sra_tmp; mkdir -p "$SRA"
    prefetch --max-size 400G -O "$SRA" "$DNA_SRR"
    fasterq-dump -Z --split-spot --size-check off --threads 8 --temp "$SRA" "$SRA/$DNA_SRR" \
      | minimap2 -ax "${MM:-map-hifi}" -t $((T - 6)) -Y -R "@RG\tID:$LINE\tSM:$LINE" "$REF" - \
      | samtools view -u -L "$C/regions.bed" - \
      | samtools sort -@ 4 -m 2G -T "$SRA/sort" -o "$C/dna.bam" -
    rm -rf "$SRA/$DNA_SRR"
  else
    samtools view -b -@ 4 -M -L "$C/regions.bed" -o "$TMPDIR/dna.bam" "$BUCKET/$DNA"
    samtools sort -@ 4 -o "$C/dna.bam" "$TMPDIR/dna.bam"
  fi
  samtools index "$C/dna.bam"
fi
bcftools mpileup -f "$REF" -R "$C/regions.bed" -I -q 20 -Q 20 -a AD,DP --max-depth 3000 -Ou "$C/dna.bam" \
  | python scripts/04_het_af.py | bgzip > "$C/het.vcf.gz"
tabix -f -p vcf "$C/het.vcf.gz"
whatshap phase --ignore-read-groups --reference "$REF" -o "$C/phased.vcf.gz" "$C/het.vcf.gz" "$C/dna.bam"
tabix -f -p vcf "$C/phased.vcf.gz"
samtools view -b -N "$C/read_names.txt" -o "$C/fusion_reads.bam" "$W/rna.pb.bam"
python scripts/05_fusion_provenance.py "$C/fusions.tsv" "$C/fusion_reads.tsv" "$C/phased.vcf.gz" \
  "$C/fusion_reads.bam" "$C/dna.bam" "$GTF" "results/lines_ctat/${LINE}_ctat.tsv"
echo "done $LINE"
