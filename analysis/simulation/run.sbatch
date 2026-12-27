#!/usr/bin/env bash
#SBATCH --job-name=fo_sim
#SBATCH --partition=bem2-cpu-normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=16:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Simulated rearrangements: design, HiFi-like and PBSIM3 ONT DNA reads, alignment, fusorigin at several tumour depths.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source $PROJ/software/miniforge3/etc/profile.d/conda.sh; conda activate $PROJ/envs/longread
REF=refs/GRCh38/genome/GRCh38.primary_assembly.genome.fa
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
SD=refs/popsv/genomicSuperDups.txt.gz
PBSIM=$PROJ/envs/sim/bin/pbsim; M=$PROJ/envs/sim/data
R=${RUN:-sim/run2}; D=$R/design; B=$R/bam; O=$R/results; T=$R/tmp
mkdir -p $D $B $O $T
TECHS=${TECHS:-"hifi ont"}

[[ -s $D/truth.tsv ]] || python sim/sim_design.py $REF $GTF $SD $D 1
if [[ ! -s $B/rna.bam ]]; then
  minimap2 -t 16 -ax splice:hq -uf $REF $D/rna.fq | samtools sort -@4 -o $B/rna.bam
  samtools index $B/rna.bam
fi

simulate() {
  local tech=$1 s=$2 p=$T/$1_$2 seed=$3
  [[ -s $B/$1_$2.bam ]] && return
  rm -f ${p}_*
  if [[ $tech == hifi ]]; then
    python sim/hifi_sim.py $D/$s.fa 15 $seed ${tech}_$s > $p.fq
    X=map-hifi
  else
    $PBSIM --strategy wgs --method qshmm --qshmm $M/QSHMM-ONT-HQ.model --accuracy-mean 0.98 \
      --length-mean 20000 --length-sd 15000 --genome $D/$s.fa --depth 15 --prefix $p --seed $seed > $p.log 2>&1
    python sim/rename_reads.py $D/$s.fa ${p} ${tech}_$s > $p.fq
    rm -f ${p}_*
    X=map-ont
  fi
  minimap2 -t 16 -ax $X $REF $p.fq | samtools sort -@4 -m 2G -o $B/$1_$2.bam
  samtools index $B/$1_$2.bam
  rm -f $p.fq
}

[[ -s $D/regions.bed ]] || fusorigin regions --calls generic:$D/calls.tsv -o $D/regions.bed
for TECH in $TECHS; do
  simulate $TECH tumour 11
  simulate $TECH normal 12
  for DP in 5 10 20; do
    F=$B/${TECH}_tumour_d$DP.bam
    [[ -s $F ]] || { samtools view -b -s 7.$(python -c "print(f'{$DP/30:.4f}'[2:])") -o $F $B/${TECH}_tumour.bam; samtools index $F; }
  done
  ln -sf ${TECH}_tumour.bam $B/${TECH}_tumour_d30.bam; ln -sf ${TECH}_tumour.bam.bai $B/${TECH}_tumour_d30.bam.bai
  Q=20; [[ $TECH == ont ]] && Q=10
  [[ -s $O/$TECH.phased.vcf.gz ]] || fusorigin snps --dna $B/${TECH}_normal.bam --reference $REF --regions $D/regions.bed --min-bq $Q --out-prefix $O/$TECH
  for DP in 5 10 20 30; do
    fusorigin run --calls generic:$D/calls.tsv --rna $B/rna.bam --dna $B/${TECH}_tumour_d$DP.bam --normal $B/${TECH}_normal.bam \
      --gtf $GTF --phased-vcf $O/$TECH.phased.vcf.gz --segdups $SD -o $O/${TECH}_d$DP.tsv
  done
done
