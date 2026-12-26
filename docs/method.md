# Method

## Merging calls

Calls with fewer than three reads (`--min-rna-reads`, applied per caller), pbfusion calls marked `LOW`, and calls
outside the primary chromosomes are dropped. A call from one caller is merged with a call from another caller when both
breakpoints agree within 5 kb, in either partner order, and their supporting RNA reads are combined. Calls from the
same caller are never merged, so isoforms and reciprocal fusions stay separate.

## DNA search windows

For each partner, the RNA alignments show which side of the RNA breakpoint was lost from the transcript: a read whose
aligned block ends at the breakpoint (within 1 kb) has lost the sequence downstream, a block that starts there has lost
the sequence upstream. The DNA junction must lie on the lost side, between the breakpoint and the end of the gene, so
the window runs from 1 kb before the breakpoint to the end of the gene plus 200 kb, capped at 500 kb. When the side is
unknown, the window is ±150 kb.

## Junctions

Primary and supplementary reads with mapping quality ≥ 20 (not duplicates) that overlap both windows give:

- a **deletion** junction: one alignment with a CIGAR deletion of at least 1 kb from one window into the other;
- a **direct** or **insertion** junction: two alignments of the same read, one in each window, adjacent in the read
  (gap ≤ 1 kb). Read sequence of 50 bp or more between them is reported as an insertion; fusorigin does not test
  whether it is templated. Jumps shorter than 1 kb on the same chromosome are ignored;
- a **chain**: the read reaches both windows only through other segments listed in its SA tag.

When the lost side of a partner is known, a junction counts only if the DNA alignment on that partner ends at the
junction on the same side as the RNA alignment does, so a rearrangement in the wrong orientation, or a deletion inside
overlapping windows that does not join the two partners as in the transcript, is not taken. Junctions are clustered
at 50 bp and chains when every intermediate segment agrees within 1 kb; the largest cluster (else the most common chain)
is reported when it has at least three reads (`--min-dna-reads`).

## Haplotype

`fusorigin snps` calls heterozygous SNPs from allele counts (minor allele fraction ≥ 0.08, ≥ 4 reads per allele,
depth ≥ 15) and phases them with WhatsHap. A DNA junction read or RNA fusion read is assigned to a haplotype when its
SNPs (base quality ≥ 10) support one haplotype at least 2:1 within one phase set; DNA votes for a partner use only SNPs
inside its window. Each partner gets the majority over reads.

## Somatic or germline

With `--normal`, the same windows are searched in the normal DNA, and normal reads count when they support the tumour
junction (both ends within 100 bp) or the same chain: 2 or more is germline, 1 ambiguous, and 0 somatic when at least
five normal reads cover both junction ends (`--min-normal-depth`); with fewer the origin is unknown. Without a normal, a junction is likely germline when a population SV explains it (`--population-sv`) or
when it joins two copies of one segmental duplication (`--segdups`). A population deletion, duplication or inversion
explains the junction when both ends are within min(1 kb, max(200 bp, 5% of its length)); an insertion at one end
explains it when its length matches the distance between the breakpoints, since tandem duplications are often stored
as insertions.

## Events and cohorts

Transcripts that share a DNA junction (within 100 bp, in either partner order) or a chain get one `event` ID;
transcripts without a junction join an event with the same gene pair. `fusorigin cohort`
flags junctions seen in more than one sample (within 5 kb), which are usually germline or reference artefacts.
