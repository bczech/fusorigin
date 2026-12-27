#!/usr/bin/env bash
#SBATCH --job-name=norm_full
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-5
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
# Matched normal HiFi DNA over the full fusorigin regions (the first extraction covered only DNA-confirmed windows).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
S=$PROJ/envs/longread/bin/samtools
LINES=(H1437 H2009 HCC1395 HCC1937 HCC1954 Hs578T)
BAMS=(1437_Normal_HiFi.GRCh38.sorted.bam 2009_Normal_HiFi.GRCh38.sorted.bam HCC1395-BL.GRCh38.bam
      1937_Normal_HiFi.GRCh38.sorted.bam 1954_Normal_HiFi.GRCh38.sorted.bam Hs578Bst_Normal_HiFi.GRCh38.sorted.bam)
BUCKET=https://storage.googleapis.com/brain-genomics-public/publications/park2024_deepsomatic/bams/HiFi/pbmm2_grch38_bams
LINE=${LINES[$SLURM_ARRAY_TASK_ID]}; N=work/lines/$LINE/normal
cd "$TMPDIR"
for try in 1 2 3; do
  $S view -b -@ 4 -M -L "$SLURM_SUBMIT_DIR/work/lines/$LINE/fusorigin/regions.bed" -o n.bam "$BUCKET/${BAMS[$SLURM_ARRAY_TASK_ID]}" && break
  sleep 60
done
cd "$SLURM_SUBMIT_DIR"
$S sort -@ 4 -o "$N/dna_full.bam" "$TMPDIR/n.bam" && $S index "$N/dna_full.bam"
echo "done $LINE $($S view -c $N/dna_full.bam) reads (old $($S view -c $N/dna.bam))"
