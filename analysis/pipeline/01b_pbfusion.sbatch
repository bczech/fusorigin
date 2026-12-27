#!/usr/bin/env bash
#SBATCH --job-name=lrf_pbfusion
#SBATCH --partition=bem2-cpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# SRA FASTQ lost the PacBio read type; mark reads as Iso-Seq transcripts for pbfusion.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate longread
T=$SLURM_CPUS_PER_TASK
B=work/rna/HCC1395_kinnex.bam
samtools view -H "$B" | sed "s/READTYPE=UNKNOWN/READTYPE=TRANSCRIPT/" > "$TMPDIR/h.sam"
samtools reheader "$TMPDIR/h.sam" "$B" > work/rna/HCC1395_kinnex.tx.bam
samtools index work/rna/HCC1395_kinnex.tx.bam
rm "$B" "$B.bai"
zcat refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz > "$TMPDIR/gencode.gtf"
[[ -s work/gencode.v50.gtf.bin ]] || pbfusion gff-cache --gtf "$TMPDIR/gencode.gtf" --gtf-out work/gencode.v50.gtf.bin
pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix work/rna/HCC1395 -t "$T" work/rna/HCC1395_kinnex.tx.bam
ls -la work/rna
