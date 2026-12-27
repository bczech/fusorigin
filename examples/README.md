# Example data

Seven simulated fusion events on GRCh38, taken from the simulation in [analysis/simulation](../analysis/simulation)
(HiFi-like DNA, 30x tumour and 30x normal, reads kept within 8 kb of each breakpoint).

| id | genes | simulated event | expected class |
|---|---|---|---|
| S001 | NAB1::UPF3A | somatic translocation | somatic_sv |
| S072 | ZNF25::ZNF248 | germline deletion | germline_sv |
| S122 | DHFR::SSBP2 | germline tandem duplication | germline_sv |
| S151 | FOXJ3::MSL3 | somatic translocation with a 395 bp insertion | somatic_sv |
| S191 | FAM98B::CRYBG1 | somatic chain through a chr11 segment | somatic_sv |
| S231 | PLA2G4C::SULT2A1 | read-through, no DNA change | no_dna_junction |
| S291 | PAIP2::CBFB | DNA carries only the reciprocal junction | no_dna_junction |

Files: `calls.tsv` (generic fusion calls), `rna.bam` (RNA reads of the calls), `tumour.bam` and `normal.bam`
(DNA), `phased.vcf.gz` (phased heterozygous SNPs from the normal), `genes.gtf.gz` (GENCODE v50 records of the
partner genes), `truth.tsv` (simulated events) and `expected.tsv` (fusorigin output).

```
bash run.sh
```

runs fusorigin and compares its output with `expected.tsv`. The same comparison runs as a test
(`tests/test_example.py`).
