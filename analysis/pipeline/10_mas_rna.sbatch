#!/usr/bin/env bash
#SBATCH --job-name=lrf_mas_rna
#SBATCH --partition=bem2-cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# HCC1395 MAS-Iso-seq (published, PRJNA1077632, SRR28000130) -> pbmm2 -> pbfusion
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate longread
T=$SLURM_CPUS_PER_TASK
mkdir -p work/rna_mas
prefetch --max-size 20G -O "$TMPDIR" SRR28000130
fasterq-dump --threads "$T" --temp "$TMPDIR" -O "$TMPDIR" "$TMPDIR/SRR28000130"
# pbfusion recognises PacBio input by read name
awk 'NR % 4 == 1 {split(substr($1, 2), a, "."); print "@m84000_240101_000000_s2/" a[2] "/ccs"; next} {print}' \
  "$TMPDIR"/SRR28000130*.fastq | gzip > raw/SRR28000130.pb.fastq.gz
pbmm2 align --preset ISOSEQ --sort -j "$T" --sample HCC1395_MAS work/GRCh38.isoseq.mmi raw/SRR28000130.pb.fastq.gz work/rna_mas/HCC1395_mas.pb.bam
samtools index work/rna_mas/HCC1395_mas.pb.bam
samtools flagstat -@ 8 work/rna_mas/HCC1395_mas.pb.bam | head -6
pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix work/rna_mas/HCC1395 -t "$T" work/rna_mas/HCC1395_mas.pb.bam
grep -vc "^#" work/rna_mas/HCC1395.breakpoints.groups.bed
