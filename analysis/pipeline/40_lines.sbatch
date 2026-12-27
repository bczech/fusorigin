#!/usr/bin/env bash
#SBATCH --job-name=fusorigin
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Run the fusorigin package on one line (pbfusion + ctat-LR-fusion calls), reusing DNA already extracted around both call sets.
# Usage: sbatch --export=ALL,LINE=HCC1395 scripts/40_lines.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate "$PROJ/envs/longread"
: "${LINE:?}"
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
W=work/lines/$LINE
F=$W/fusorigin
mkdir -p "$F" results/fusorigin
PB=$W/$LINE.breakpoints.groups.bed
[[ -s $PB ]] || PB=work/rna/$LINE.breakpoints.groups.bed
CT=$W/ctat/out/fusion_intermediates_dir/LR-FI.mm2.fusion_transcripts.breakpoint_info.tsv.w_LR_FFPM.wAnnot.post_blast_and_promiscuity_filter.filt_by_min_reads.filt_by_min_dom_iso_frac
DV2=$W/v2/dna.bam; [[ -s $DV2 ]] || DV2=$W/dna.bam
fusorigin regions --calls pbfusion:"$PB" --calls ctat:"$CT" --flank 500000 -o "$F/regions.bed"
# one tumour BAM from the two extractions, without duplicated records
samtools merge -f -@ 4 -o - "$DV2" "$W/ctat/dna.bam" | samtools view -h - \
  | awk -F'\t' '/^@/ {print; next} !seen[$1 FS $2 FS $3 FS $4]++' | samtools sort -@ 4 -o "$F/tumour.bam" -
samtools index "$F/tumour.bam"
fusorigin snps --dna "$F/tumour.bam" --reference "$REF" --regions "$F/regions.bed" --out-prefix "$F/$LINE"
NORM=()
[[ -s $W/normal/dna.bam ]] && NORM=(--normal "$W/normal/dna.bam")
fusorigin run --calls pbfusion:"$PB" --calls ctat:"$CT" --rna "$W/rna.pb.bam" --dna "$F/tumour.bam" "${NORM[@]}" \
  --gtf "$GTF" --phased-vcf "$F/$LINE.phased.vcf.gz" -o "results/fusorigin/$LINE.fusorigin.tsv"
echo "done $LINE"
