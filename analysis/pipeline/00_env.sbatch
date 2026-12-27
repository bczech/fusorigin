#!/usr/bin/env bash
#SBATCH --job-name=lrf_env
#SBATCH --partition=bem2-cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
set -euo pipefail
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
mamba create -y -n longread -c conda-forge -c bioconda \
  sra-tools pbmm2 pbfusion samtools bcftools htslib whatshap pysam python=3.11
conda activate longread
for t in fasterq-dump pbmm2 pbfusion samtools bcftools whatshap; do echo "$t: $(command -v $t)"; done
pbfusion --version; samtools --version | head -1; whatshap --version
