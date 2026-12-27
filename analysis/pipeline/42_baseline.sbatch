#!/usr/bin/env bash
#SBATCH --job-name=lrf_base
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Baseline for fusorigin: genome SV callers (Sniffles2, Severus) on the same tumour/normal DNA regions.
# Usage: sbatch --export=ALL,LINE=H1437,NORMAL=1437_Normal_HiFi.GRCh38.sorted.bam scripts/42_baseline.sbatch  (NORMAL empty = tumour only)
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
: "${LINE:?}"
REF=$PWD/refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
BUCKET=https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/HiFi/pbmm2_grch38_bams
W=work/lines/$LINE
F=$W/fusorigin
B=$W/baseline
mkdir -p "$B"
conda activate "$PROJ/envs/svcall"
if [[ -n ${NORMAL:-} && ! -s $B/normal.bam.bai ]]; then
  (cd "$TMPDIR" && samtools view -b -@ 4 -M -L "$SLURM_SUBMIT_DIR/$F/regions.bed" -o n.bam "$BUCKET/$NORMAL")
  samtools sort -@ 8 -o "$B/normal.bam" "$TMPDIR/n.bam" && samtools index "$B/normal.bam"
fi
sniffles --input "$F/tumour.bam" --reference "$REF" --snf "$B/tumour.snf" --vcf "$B/sniffles_tumour.vcf" --threads 16 --sample-id tumour
SEV=(--target-bam "$F/tumour.bam")
if [[ -n ${NORMAL:-} ]]; then
  sniffles --input "$B/normal.bam" --reference "$REF" --snf "$B/normal.snf" --vcf "$B/sniffles_normal.vcf" --threads 16 --sample-id normal
  sniffles --input "$B/tumour.snf" "$B/normal.snf" --vcf "$B/sniffles_multi.vcf" --threads 16
  SEV+=(--control-bam "$B/normal.bam")
fi
VNTR=$(ls "$CONDA_PREFIX"/share/severus*/vntrs/human_GRCh38_no_alt_analysis_set.trf.bed 2>/dev/null | head -1 || true)
[[ -n $VNTR ]] && SEV+=(--vntr-bed "$VNTR")
rm -rf "$B/severus"
severus "${SEV[@]}" --out-dir "$B/severus" -t 16 --min-support 3
echo "done $LINE"
