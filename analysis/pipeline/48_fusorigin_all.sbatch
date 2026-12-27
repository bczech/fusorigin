#!/usr/bin/env bash
#SBATCH --job-name=fo2_all
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# fusorigin (after the review fixes) on all lines: matched normal, tumour-only, and ONT DNA.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source $PROJ/software/miniforge3/etc/profile.d/conda.sh; conda activate $PROJ/envs/longread
(cd fusorigin && pip install -q -e . && python -m pytest -q tests)
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
P=refs/popsv
GERM=(--population-sv $P/variants_GRCh38_sv_insdel_sym_HGSVC2024v1.0.vcf.gz --population-sv $P/variants_GRCh38_sv_inv_sym_HGSVC2024v1.0.vcf.gz --segdups $P/genomicSuperDups.txt.gz)
R=results/fo2; mkdir -p $R/normal $R/tonly $R/ont
calls() {
  local W=work/lines/$1 PB CT
  PB=$W/$1.breakpoints.groups.bed; [[ -s $PB ]] || PB=work/rna/$1.breakpoints.groups.bed
  CT=$W/ctat/out/fusion_intermediates_dir/LR-FI.mm2.fusion_transcripts.breakpoint_info.tsv.w_LR_FFPM.wAnnot.post_blast_and_promiscuity_filter.filt_by_min_reads.filt_by_min_dom_iso_frac
  echo --calls pbfusion:$PB --calls ctat:$CT --rna $W/rna.pb.bam
}
C=(); CT_=()
for LINE in H1437 H2009 HCC1395 HCC1937 HCC1954 Hs578T SKBR3; do
  W=work/lines/$LINE; F=$W/fusorigin
  ARGS=($(calls $LINE) --dna $F/tumour.bam --gtf $GTF --phased-vcf $F/$LINE.phased.vcf.gz "${GERM[@]}")
  echo "== $LINE" >&2
  NB=$W/normal/dna_full.bam; [[ -s $NB ]] || NB=$W/normal/dna.bam
  if [[ -s $NB ]]; then
    /usr/bin/time -v fusorigin run "${ARGS[@]}" --normal $NB -o $R/normal/$LINE.tsv 2> $R/normal/$LINE.time
  else
    fusorigin run "${ARGS[@]}" -o $R/normal/$LINE.tsv
  fi
  fusorigin run "${ARGS[@]}" -o $R/tonly/$LINE.tsv
  C+=($LINE=$R/normal/$LINE.tsv); CT_+=($LINE=$R/tonly/$LINE.tsv)
done
fusorigin cohort "${C[@]}" -o $R/normal/cohort.tsv
fusorigin cohort "${CT_[@]}" -o $R/tonly/cohort.tsv
for LINE in HCC1395 HCC1187; do
  W=work/lines/$LINE; O=$W/ont
  echo "== ONT $LINE" >&2
  fusorigin run $(calls $LINE) --dna $O/tumour.bam --normal $O/normal.bam --gtf $GTF --phased-vcf $O/phased.vcf.gz "${GERM[@]}" -o $R/ont/$LINE.tsv
done
echo done
