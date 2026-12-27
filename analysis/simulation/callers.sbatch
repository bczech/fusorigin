#!/usr/bin/env bash
#SBATCH --job-name=fo_simsv
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sniffles2 and Severus on the simulated tumour/normal DNA (30x).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"; conda activate "$PROJ/envs/svcall"
REF=$PWD/refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
R=${RUN:-sim/run2}; B=$R/bam; O=$R/callers
VNTR=$(ls "$CONDA_PREFIX"/share/severus*/vntrs/human_GRCh38_no_alt_analysis_set.trf.bed 2>/dev/null | head -1 || true)
for TECH in ${TECHS:-hifi ont}; do
  mkdir -p $O/$TECH
  sniffles --input $B/${TECH}_tumour.bam --reference $REF --vcf $O/$TECH/sniffles_tumour.vcf --threads 16 --sample-id tumour
  SEV=(--target-bam $B/${TECH}_tumour.bam --control-bam $B/${TECH}_normal.bam --out-dir $O/$TECH/severus -t 16 --min-support 3)
  [[ -n $VNTR ]] && SEV+=(--vntr-bed "$VNTR")
  rm -rf $O/$TECH/severus
  severus "${SEV[@]}"
done
