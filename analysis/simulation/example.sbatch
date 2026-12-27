#!/bin/bash
# Extracts the examples/ data set (seven events) from the simulation run and records the expected output.
#SBATCH --job-name=fo_example
#SBATCH --partition=bem2-cpu-normal
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source $PROJ/software/miniforge3/etc/profile.d/conda.sh; conda activate $PROJ/envs/longread
R=sim/run2; B=$R/bam; D=$R/design; X=sim/example; mkdir -p $X
IDS="S001 S072 S122 S151 S191 S231 S291"
GTF=refs/GRCh38/annotation/gencode.v50.annotation.gtf.gz
pat=$(echo $IDS | tr ' ' '|')
awk -F'\t' -v p="^($pat)\$" 'NR==1 || $1~p' $D/calls.tsv > $X/calls.tsv
awk -F'\t' -v p="^($pat)\$" 'NR==1 || $1~p' $D/truth.tsv > $X/truth.tsv
awk -F'\t' -v p="^($pat)\$" 'NR>1 && $1~p {print $5"\t"($6>8000?$6-8000:0)"\t"$6+8000; print $8"\t"$9-8000"\t"$9+8000
  if ($14!="") {split($14,c,"[:-]"); print c[1]"\t"c[2]-8000"\t"c[3]+8000}}' $D/truth.tsv | sort -k1,1 -k2,2n > $X/dna.bed
awk -F'\t' -v p="^($pat)\$" 'NR>1 && $1~p {print $3"\t"$4-60000"\t"$4+60000; print $5"\t"$6-60000"\t"$6+60000}' $D/calls.tsv | sort -k1,1 -k2,2n > $X/snp.bed
for s in tumour normal; do
  samtools view -b -L $X/dna.bed -M $B/hifi_$s.bam | samtools sort -o $X/${s}.bam; samtools index $X/${s}.bam
done
samtools view -b -N <(awk -F'\t' 'NR>1{gsub(",","\n",$7); print $7}' $X/calls.tsv) $B/rna.bam | samtools sort -o $X/rna.bam; samtools index $X/rna.bam
bcftools view -R $X/snp.bed -Oz -o $X/phased.vcf.gz $R/results/hifi.phased.vcf.gz; bcftools index -t $X/phased.vcf.gz
genes=$(awk -F'\t' 'NR>1{split($2,g,"::"); print g[1]; print g[2]}' $X/calls.tsv | sort -u | tr '\n' '|' | sed 's/|$//')
zcat $GTF | awk -F'\t' -v p="gene_name \"($genes)\";" '$0!~/^#/ && $3~/^(gene|transcript|exon)$/ && $9~p' | gzip > $X/genes.gtf.gz
fusorigin run --calls generic:$X/calls.tsv --rna $X/rna.bam --dna $X/tumour.bam --normal $X/normal.bam \
  --gtf $X/genes.gtf.gz --phased-vcf $X/phased.vcf.gz -o $X/expected.tsv
ls -la $X; cut -f1-12 $X/expected.tsv | head -20
