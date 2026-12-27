# Convert ctat-LR-fusion predictions into the fusion/read/region tables used by 05_fusion_provenance.py.
import sys
import re
pred, out_prefix, flank = sys.argv[1], sys.argv[2], int(sys.argv[3])
min_reads = int(sys.argv[4]) if len(sys.argv) > 4 else 3
fus, regions = [], []
with open(pred) as fh:
    hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
    for i, line in enumerate(fh):
        d = dict(zip(hdr, line.rstrip("\n").split("\t")))
        c1, p1 = d["LeftBreakpoint"].split(":")[:2]
        c2, p2 = d["RightBreakpoint"].split(":")[:2]
        if not (re.fullmatch(r"chr[0-9XY]+", c1) and re.fullmatch(r"chr[0-9XY]+", c2)):
            continue
        genes = d["LeftGene"].split("^")[0] + "," + d["RightGene"].split("^")[0]
        reads = [r for r in d["LR_accessions"].split(",") if r]
        if len(reads) < min_reads:
            continue
        fus.append((f"CT{i}", "CTAT", genes, len(reads) or int(float(d["num_LR"])), c1, int(p1), c2, int(p2), reads))
        regions += [(c1, max(0, int(p1) - flank), int(p1) + flank), (c2, max(0, int(p2) - flank), int(p2) + flank)]
with open(out_prefix + "fusions.tsv", "w") as o:
    o.write("id\tconf\tgenes\trc\tchr1\tpos1\tchr2\tpos2\n")
    for f in fus:
        o.write("\t".join(map(str, f[:8])) + "\n")
with open(out_prefix + "fusion_reads.tsv", "w") as o:
    for f in fus:
        for r in f[8]:
            o.write(f"{f[0]}\t{r}\n")
with open(out_prefix + "read_names.txt", "w") as o:
    o.write("\n".join(sorted({r for f in fus for r in f[8]})) + "\n")
regions.sort(); merged = []
for c, s, e in regions:
    if merged and merged[-1][0] == c and s <= merged[-1][2]:
        merged[-1][2] = max(merged[-1][2], e)
    else:
        merged.append([c, s, e])
with open(out_prefix + "regions.bed", "w") as o:
    for c, s, e in merged:
        o.write(f"{c}\t{s}\t{e}\n")
print(f"ctat fusions: {len(fus)}; regions: {len(merged)}; Mb: {sum(e - s for _, s, e in merged) / 1e6:.1f}")
