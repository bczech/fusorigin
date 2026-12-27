#!/usr/bin/env bash
# Runs fusorigin on the simulated example and compares the result with expected.tsv.
set -euo pipefail
cd "$(dirname "$0")"
fusorigin run --calls generic:calls.tsv --rna rna.bam --dna tumour.bam --normal normal.bam \
  --gtf genes.gtf.gz --phased-vcf phased.vcf.gz -o out.tsv
diff <(grep -v '^#' expected.tsv) <(grep -v '^#' out.tsv) && echo "output matches expected.tsv"
