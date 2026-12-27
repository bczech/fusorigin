#!/usr/bin/env bash
#SBATCH --job-name=lrf_pbfusion
#SBATCH --partition=bem2-cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# pbfusion recognises PacBio input by read name; SRA names (SRRxxx.N) become movie/N/ccs.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate longread
T=$SLURM_CPUS_PER_TASK
samtools view -h -@ 4 work/rna/HCC1395_kinnex.tx.bam \
  | awk 'BEGIN{OFS="\t"} /^@/{print; next} {split($1, a, "."); $1 = "m84000_250101_000000_s1/" a[2] "/ccs"; print}' \
  | samtools view -b -@ 8 -o work/rna/HCC1395_kinnex.pb.bam
samtools index work/rna/HCC1395_kinnex.pb.bam
rm work/rna/HCC1395_kinnex.tx.bam work/rna/HCC1395_kinnex.tx.bam.bai
pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix work/rna/HCC1395 -t "$T" work/rna/HCC1395_kinnex.pb.bam
grep -vc "^#" work/rna/HCC1395.breakpoints.groups.bed
