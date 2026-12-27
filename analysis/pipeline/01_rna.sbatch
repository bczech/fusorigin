#!/usr/bin/env bash
#SBATCH --job-name=lrf_rna
#SBATCH --partition=bem2-cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# HCC1395 PacBio Kinnex (CASTLE release 4, SRR40571719) -> pbmm2 -> pbfusion
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate longread
T=$SLURM_CPUS_PER_TASK
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz

mkdir -p raw work/rna
if [[ ! -s raw/SRR40571719.fastq.gz ]]; then
  prefetch --max-size 20G -O "$TMPDIR" SRR40571719
  fasterq-dump --threads "$T" --temp "$TMPDIR" -O "$TMPDIR" "$TMPDIR/SRR40571719"
  ls -la "$TMPDIR"
  gzip -c "$TMPDIR"/SRR40571719*.fastq > raw/SRR40571719.fastq.gz
fi
echo "reads: $(( $(zcat raw/SRR40571719.fastq.gz | wc -l) / 4 ))"

[[ -s work/GRCh38.isoseq.mmi ]] || pbmm2 index --preset ISOSEQ "$REF" work/GRCh38.isoseq.mmi
pbmm2 align --preset ISOSEQ --sort -j "$T" --sample HCC1395 work/GRCh38.isoseq.mmi raw/SRR40571719.fastq.gz work/rna/HCC1395_kinnex.bam
samtools index work/rna/HCC1395_kinnex.bam
samtools flagstat -@ 8 work/rna/HCC1395_kinnex.bam

zcat "$GTF" > "$TMPDIR/gencode.gtf"
pbfusion gff-cache --gtf "$TMPDIR/gencode.gtf" --gtf-out work/gencode.v50.gtf.bin
pbfusion discover --gtf work/gencode.v50.gtf.bin --output-prefix work/rna/HCC1395 -t "$T" work/rna/HCC1395_kinnex.bam
ls -la work/rna
