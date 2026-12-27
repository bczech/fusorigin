# Parse pbfusion calls; write fusion table, RNA read lists and DNA regions around both breakpoints.
import sys
import re
bed, out_prefix, flank = sys.argv[1], sys.argv[2], int(sys.argv[3])
fus, regions = [], []
for line in open(bed):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    info = dict(kv.split("=", 1) for kv in f[10].split(";") if "=" in kv)
    extra = dict(kv.split("=", 1) for kv in f[11].split(";") if "=" in kv)
    if not info.get("CL", "").startswith("FUSION") or f[7] == "LOW" or int(info["RC"]) < 3:
        continue
    rec = dict(id=f[6], conf=f[7], chr1=f[0], pos1=int(f[1]), chr2=f[3], pos2=int(f[4]),
               genes=info.get("GN", "NA"), rc=int(info["RC"]), reads=extra["RN"].split(","))
    if not (re.fullmatch(r"chr[0-9XY]+", rec["chr1"]) and re.fullmatch(r"chr[0-9XY]+", rec["chr2"])):
        continue
    fus.append(rec)
    for c, p in ((rec["chr1"], rec["pos1"]), (rec["chr2"], rec["pos2"])):
        regions.append((c, max(0, p - flank), p + flank))
with open(out_prefix + "fusions.tsv", "w") as o:
    o.write("id\tconf\tgenes\trc\tchr1\tpos1\tchr2\tpos2\n")
    for r in fus:
        o.write(f"{r['id']}\t{r['conf']}\t{r['genes']}\t{r['rc']}\t{r['chr1']}\t{r['pos1']}\t{r['chr2']}\t{r['pos2']}\n")
with open(out_prefix + "fusion_reads.tsv", "w") as o:
    for r in fus:
        for n in r["reads"]:
            o.write(f"{r['id']}\t{n}\n")
with open(out_prefix + "read_names.txt", "w") as o:
    o.write("\n".join(sorted({n for r in fus for n in r["reads"]})) + "\n")
regions.sort()
merged = []
for c, s, e in regions:
    if merged and merged[-1][0] == c and s <= merged[-1][2]:
        merged[-1][2] = max(merged[-1][2], e)
    else:
        merged.append([c, s, e])
with open(out_prefix + "regions.bed", "w") as o:
    for c, s, e in merged:
        o.write(f"{c}\t{s}\t{e}\n")
print(f"fusions kept: {len(fus)}; DNA regions: {len(merged)}; total Mb: {sum(e - s for _, s, e in merged) / 1e6:.1f}")
