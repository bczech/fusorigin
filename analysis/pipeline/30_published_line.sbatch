#!/usr/bin/env bash
#SBATCH --job-name=lrf_pub
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=60:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Published line: long-read RNA (SRA) -> pbfusion; tumour HiFi/ONT WGS (SRA) streamed through minimap2,
# keeping only reads within 1 Mb of fusion breakpoints; then phasing as in 20_run_line.
# Usage: sbatch --export=ALL,LINE=SKBR3,SRR=SRR28000125,DNA_SRR=SRR41477744,MM=map-hifi scripts/30_published_line.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate longread
: "${LINE:?}" "${SRR:?}" "${DNA_SRR:?}" "${MM:=map-hifi}"
T=$SLURM_CPUS_PER_TASK
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
W=work/lines/$LINE
SRA=work/sra_tmp
mkdir -p "$W" "$SRA" results/lines

if [[ ! -s $W/rna.pb.bam ]]; then
  prefetch --max-size 80G -O "$SRA" "$SRR"
  fasterq-dump --threads 16 --temp "$SRA" -O "$SRA" "$SRA/$SRR"
  awk 'NR % 4 == 1 {split(substr($1, 2), a, "."); print "@m84000_240101_000000_s2/" a[2] "/ccs"; next} {print}' \
    "$SRA/$SRR"*.fastq > "$SRA/rna.fastq"
  rm -rf "$SRA/$SRR" "$SRA/$SRR"*.fastq
  pbmm2 align --preset ISOSEQ --sort -j "$T" --sample "$LINE" work/GRCh38.isoseq.mmi "$SRA/rna.fastq" "$W/rna.pb.bam"
  samtools index "$W/rna.pb.bam"
  rm -f "$SRA/rna.fastq"
fi
echo "RNA reads: $(samtools view -c -F 0x900 "$W/rna.pb.bam")"
[[ -s $W/$LINE.breakpoints.groups.bed ]] || \
  pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix "$W/$LINE" -t "$T" "$W/rna.pb.bam"
python scripts/02_regions.py "$W/$LINE.breakpoints.groups.bed" "$W/" 150000
python scripts/02_regions.py "$W/$LINE.breakpoints.groups.bed" "$W/wide_" 1000000

if [[ ! -s $W/dna.bam.bai ]]; then
  prefetch --max-size 400G -O "$SRA" "$DNA_SRR"
  fasterq-dump -Z --split-spot --threads 8 --temp "$SRA" "$SRA/$DNA_SRR" \
    | minimap2 -ax "$MM" -t $((T - 10)) -Y -R "@RG\tID:$LINE\tSM:$LINE" "$REF" - \
    | samtools view -u -L "$W/wide_regions.bed" - \
    | samtools sort -@ 4 -m 2G -T "$SRA/sort" -o "$W/dna.bam" -
  samtools index "$W/dna.bam"
  rm -rf "$SRA/$DNA_SRR"
fi
echo "DNA reads kept: $(samtools view -c -F 0x900 "$W/dna.bam")"

bcftools mpileup -f "$REF" -R "$W/regions.bed" -q 20 -Q 20 -a AD,DP --max-depth 500 -Ou "$W/dna.bam" \
  | bcftools call -m -v -Ou | bcftools view -v snps -i 'QUAL>=30 && INFO/DP>=15 && GT="het"' -Oz -o "$W/het.vcf.gz"
bcftools index -f -t "$W/het.vcf.gz"
whatshap phase --ignore-read-groups --reference "$REF" -o "$W/phased.vcf.gz" "$W/het.vcf.gz" "$W/dna.bam"
bcftools index -f -t "$W/phased.vcf.gz"
samtools view -b -N "$W/read_names.txt" -o "$W/fusion_reads.bam" "$W/rna.pb.bam"
python scripts/03_phase_fusions.py "$W/fusions.tsv" "$W/fusion_reads.tsv" "$W/phased.vcf.gz" \
  "$W/fusion_reads.bam" "$W/dna.bam" "results/lines/${LINE}_fusion_phasing.tsv"
echo "done $LINE"
