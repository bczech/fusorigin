#!/usr/bin/env bash
#SBATCH --job-name=ont_finish
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Index merged regional BAMs after 46_ont_tail and remove the tail parts.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"; conda activate "$PROJ/envs/longread"
O=work/lines/${LINE:?}/ont
for s in tumour normal; do
  samtools quickcheck "$O/$s.bam"
  for t in "$O/$s".tail*.bam; do  # parts are removed only if the merged BAM is newer
    [[ -e $t ]] || continue
    [[ $O/$s.bam -nt $t ]] || { echo "$s: $t not merged" >&2; exit 1; }
    rm -f "$t" "$t.bai"
  done
  samtools index -@ 4 "$O/$s.bam"
  echo "$s: $(samtools view -c -F 0x900 "$O/$s.bam") reads, $(samtools view -F 0x900 "$O/$s.bam" | cut -f1 | sort | uniq -d | wc -l) duplicated names"
done
