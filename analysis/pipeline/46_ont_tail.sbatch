#!/usr/bin/env bash
#SBATCH --job-name=ont_tail
#SBATCH --partition=bem2-cpu-normal
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Reads after a corrupt record in the ENA FASTQ, taken from SRA by spot range, aligned and merged into the regional BAM.
# Usage: sbatch --export=ALL,LINE=HCC1187,RUN=SRR32171610,FROM=10573936,S=normal scripts/46_ont_tail.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"; conda activate "$PROJ/envs/longread"
: "${LINE:?}" "${RUN:?}" "${FROM:?}" "${S:?}"
T=$SLURM_CPUS_PER_TASK
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
O=work/lines/$LINE/ont
TMP=work/sra_tmp/tail_${LINE}_$S
mkdir -p "$TMP"
fastq-dump --stdout -N "$FROM" "$RUN" \
  | minimap2 -ax map-ont -t $((T - 4)) -Y -R "@RG\tID:$LINE\tSM:$LINE" "$REF" - \
  | samtools view -u -L "$O/regions.bed" - \
  | samtools sort -@ 4 -m 2G -T "$TMP/sort" -o "$O/$S.tail.bam" -
samtools index "$O/$S.tail.bam"
echo "tail reads: $(samtools view -c -F 0x900 "$O/$S.tail.bam"), first: $(samtools view "$O/$S.tail.bam" | cut -f1 | sort -t. -k2,2n | head -1)"
samtools merge -f -@ 4 "$O/$S.merged.bam" "$O/$S.bam" "$O/$S".tail*.bam
mv "$O/$S.merged.bam" "$O/$S.bam"
samtools index "$O/$S.bam"
rm -rf "$TMP" "$O/$S".tail*.bam*
echo "done $LINE $S: $(samtools view -c -F 0x900 "$O/$S.bam") reads"
