# Heterozygous SNPs from allele depths (not caller GT), so imbalanced sites in amplicons are kept.
import sys
import pysam
min_dp, min_alt, min_frac = 15, 4, 0.08
vin = pysam.VariantFile("-")
out = sys.stdout
out.write("##fileformat=VCFv4.2\n")
for c in vin.header.contigs.values():
    out.write(f"##contig=<ID={c.name},length={c.length}>\n")
out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n')
out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
for r in vin:
    if len(r.ref) != 1:
        continue
    ad = r.samples[0]["AD"]
    if ad is None or ad[0] is None:
        continue
    alts = [(ad[i + 1] or 0, a) for i, a in enumerate(r.alts or ()) if len(a) == 1 and a in "ACGT"]
    if not alts:
        continue
    n_alt, alt = max(alts)
    n_ref = ad[0]
    dp = n_ref + n_alt
    if dp < min_dp or n_alt < min_alt or n_ref < min_alt or min(n_ref, n_alt) / dp < min_frac:
        continue
    out.write(f"{r.chrom}\t{r.pos}\t.\t{r.ref}\t{alt}\t.\tPASS\t.\tGT:AD\t0/1:{n_ref},{n_alt}\n")
