# Output of `fusorigin run`

One tab-separated row per fusion transcript (after merging calls from all callers). Missing values are `NA`.
Partner A is the 5' partner as reported by the caller.

| Column | Meaning |
|---|---|
| `event` | Event ID within the sample. Isoforms that share a DNA junction (within 100 bp), a chain or a gene pair get the same ID. |
| `isoforms` | Number of rows (transcript breakpoint pairs) in this event. |
| `id` | Fusion ID from the first caller that reported it. |
| `callers` | Callers that reported the fusion (comma-separated). |
| `genes` | Partner genes. |
| `rna_reads` | Supporting long RNA reads (union over callers). |
| `chr_A`, `pos_A`, `chr_B`, `pos_B` | RNA breakpoints. |
| `window_A`, `window_B` | DNA search windows, from the RNA breakpoint towards the part of the gene lost from the transcript. |
| `dna_type` | `direct`, `deletion` (one alignment with a long deletion), `insertion` (templated insertion of at least 50 bp at the junction), `chain` (the partners are joined through other segments) or `none`. |
| `dna_reads` | Reads in the largest DNA junction cluster (or reads supporting the chain). |
| `dna_bp_A`, `dna_bp_B` | DNA junction coordinates (median over reads). |
| `dna_dist_A`, `dna_dist_B` | Distance from the DNA junction to the RNA breakpoint. |
| `insert_bp` | Unaligned read sequence between the two partners at the junction. |
| `chain`, `chain_reads` | Intermediate segments of the most common chain and the reads supporting it. |
| `normal_reads` | Junction reads in the matched normal. |
| `population_sv` | Population SV that explains the junction, as `TYPE:length:allele frequency`. |
| `segdup` | `paralog_pair` if the junction joins two copies of one segmental duplication, `segdup` if it touches one. |
| `origin` | `somatic` (0 normal reads), `germline` (at least 2), `ambiguous` (1), or `likely_germline` (no normal; population SV or paralog pair). |
| `rna_hap_A`, `rna_hap_B` | Haplotype of the partner from RNA reads, as `phase_set:haplotype(reads)`. |
| `dna_hap_A`, `dna_hap_B` | The same from DNA junction reads. |
| `dna_bridging_reads` | DNA junction reads informative on both partners. |
| `hap_concordance_A`, `hap_concordance_B` | `yes` if RNA and DNA give the same haplotype in the same phase set. |
| `het_snps_A`, `het_snps_B` | Phased heterozygous SNPs within 150 kb of each RNA breakpoint. |
| `class` | `somatic_sv`, `germline_sv`, `likely_germline_sv`, `dna_supported` (junction found, origin unknown) or `no_dna_junction`. |
| `flags` | `readthrough_candidate` (no junction, partners within 300 kb), `weak_dna` (1-2 junction reads), `recurrent_in:...` (from `fusorigin cohort`). |
