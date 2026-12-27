#!/usr/bin/env bash
#SBATCH --job-name=minda_fetch
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Severus paper supporting data (Zenodo 14541057): download, list, extract truth sets and Minda evaluations.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/refs/severus_zenodo"
U=https://zenodo.org/api/records/14541057/files
curl -sSL --retry 20 --retry-delay 30 -C - -o scripts_and_commands.tar.gz "$U/scripts_and_commands.tar.gz/content"
until curl -sSL --retry 20 --retry-delay 60 -C - -o calls.tar.gz "$U/variant_calls_and_benchmarks.tar.gz/content"; do sleep 120; done
tar tzf calls.tar.gz > calls.list
grep -i -E "truth|minda|ensemble" calls.list > keep.list || true
tar xzf calls.tar.gz -T keep.list
echo done
