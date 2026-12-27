# fusorigin

Genomic origin of fusion transcripts called from long-read RNA, using long-read DNA (PacBio HiFi or ONT) of the same sample.

A fusion transcript alone does not say how it arose. For each fusion, fusorigin:

- searches the tumour DNA for the junction, in a window oriented by the RNA alignment (from the breakpoint to the end of the gene on the side lost from the transcript);
- reports the junction and its type: direct, deletion, templated insertion or a chain through other segments;
- checks the matched normal (somatic or germline), or, without a normal, a population SV catalogue and segmental duplications;
- assigns the haplotype on which the fusion arose, from phased heterozygous SNPs in DNA and RNA reads;
- labels fusions without any DNA junction (read-through, trans-splicing or artefact candidates) and flags junctions that recur across samples.

## Installation

```
pip install .
```

fusorigin needs Python 3.11 or newer and pysam. `fusorigin snps` also calls `bcftools` and `whatshap`, which must be on `PATH`.

## Usage

```
# DNA regions to extract (or stream) from whole-genome BAMs
fusorigin regions --calls pbfusion:S.breakpoints.groups.bed --calls ctat:S.ctat.tsv -o S.regions.bed

# heterozygous SNPs in those regions, phased with WhatsHap
fusorigin snps --dna tumour.bam --reference GRCh38.fa --regions S.regions.bed --out-prefix S

# one row per fusion transcript
fusorigin run --calls pbfusion:S.breakpoints.groups.bed --calls ctat:S.ctat.tsv \
    --rna S.rna.bam --dna tumour.bam --normal normal.bam \
    --gtf gencode.gtf.gz --phased-vcf S.phased.vcf.gz -o S.fusorigin.tsv

# several samples; flags junctions found in more than one
fusorigin cohort A=A.fusorigin.tsv B=B.fusorigin.tsv -o cohort.tsv
```

Call sets are given as `KIND:PATH`, where `KIND` is `pbfusion` (`*.breakpoints.groups.bed`), `ctat`
(ctat-LR-fusion predictions) or `generic` (a table of breakpoints and supporting read names).

Without a matched normal, add a population SV catalogue and segmental duplications, for example the HGSVC3
GRCh38 release and UCSC `genomicSuperDups`:

```
fusorigin run ... \
    --population-sv variants_GRCh38_sv_insdel_sym_HGSVC2024v1.0.vcf.gz \
    --population-sv variants_GRCh38_sv_inv_sym_HGSVC2024v1.0.vcf.gz \
    --segdups genomicSuperDups.txt.gz
```

The output columns are described in [docs/output.md](docs/output.md) and the method in [docs/method.md](docs/method.md).

A small simulated data set with the expected output is in [examples/](examples/) (`bash examples/run.sh`).

The scripts behind the manuscript results, including the simulated rearrangements, are in [analysis/](analysis/).

## Licence

MIT
