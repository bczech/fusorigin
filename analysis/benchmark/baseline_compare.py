# fusorigin vs genome SV callers: for each fusion event, is there an SV call joining its two DNA search windows?
# Usage: baseline_compare.py LINE fusorigin.tsv sniffles.vcf severus_all.vcf [severus_somatic.vcf] [sniffles_multi.vcf]
import csv
import gzip
import re
import sys
from collections import Counter

def vcf_svs(path, somatic_from_multi=False):
    out = []
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if f[6] not in ("PASS", "."):
            continue
        info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
        t = info.get("SVTYPE", "")
        if somatic_from_multi:  # tumour carries it, normal 0/0
            gts = [s.split(":")[0] for s in f[9:11]]
            if not (gts[0] not in ("0/0", "./.", "0|0") and gts[1] in ("0/0", "0|0")):
                continue
        sup = int(info.get("SUPPORT", info.get("DV", 99)) or 99)
        if t == "BND":
            m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", f[4])
            if not m:
                continue
            out.append((f[0], int(f[1]), m.group(1), int(m.group(2)), t, sup))
        elif t in ("DEL", "DUP", "INV", "INS"):
            end = int(info.get("END", f[1]))
            if t == "INS":
                continue  # novel-sequence insertions do not join two loci
            out.append((f[0], int(f[1]), f[0], end, t, sup))
    return out

def win(s):
    c, r = s.rsplit(":", 1)
    a, b = r.split("-")
    return c, int(a), int(b)

def inside(c, p, w):
    return c == w[0] and w[1] <= p <= w[2]

def hit(svs, wa, wb, bp=None, tol=1000, rna_span=None):
    best = None
    for c1, p1, c2, p2, t, sup in svs:
        for (x1, y1, x2, y2) in ((c1, p1, c2, p2), (c2, p2, c1, p1)):
            if bp is None and rna_span and x1 == x2 and abs(y1 - y2) < 0.5 * rna_span:
                continue  # SV nested between the partners cannot join them
            if inside(x1, y1, wa) and inside(x2, y2, wb):
                d = None if bp is None else max(abs(y1 - bp[0]), abs(y2 - bp[1]))
                if best is None or (d is not None and (best[1] is None or d < best[1])):
                    best = (t, d)
    if best and bp is not None and (best[1] is None or best[1] > tol):
        return ("far", best[1])
    return best

line, fp = sys.argv[1], sys.argv[2]
sets = {"sniffles": vcf_svs(sys.argv[3]), "severus": vcf_svs(sys.argv[4])}
if len(sys.argv) > 5 and sys.argv[5] != "-":
    sets["severus_som"] = vcf_svs(sys.argv[5])
if len(sys.argv) > 6:
    sets["sniffles_som"] = vcf_svs(sys.argv[6], somatic_from_multi=True)
seen, tab = set(), Counter()
w = csv.writer(sys.stdout, delimiter="\t")
w.writerow(["line", "event", "genes", "class", "fusorigin_type", "fusorigin_reads"] + list(sets))
for r in csv.DictReader((x for x in open(fp) if not x.startswith("#")), delimiter="\t"):
    if r["event"] in seen:
        continue
    seen.add(r["event"])
    wa, wb = win(r["window_A"]), win(r["window_B"])
    bp = None if r["dna_bp_A"] == "NA" else (int(r["dna_bp_A"]), int(r["dna_bp_B"]))
    span = abs(int(r["pos_A"]) - int(r["pos_B"])) if r["chr_A"] == r["chr_B"] else None
    res = {k: hit(v, wa, wb, bp, rna_span=span) for k, v in sets.items()}
    fp_yes = r["class"] in ("somatic_sv", "germline_sv", "dna_supported")
    for k, h in res.items():
        tab[(k, fp_yes, bool(h) and h[0] != "far")] += 1
    w.writerow([line, r["event"], r["genes"], r["class"], r["dna_type"], r["dna_reads"]]
               + ["-" if not h else f"{h[0]}:{h[1]}" for h in res.values()])
for k in sets:
    print(f"# {line} {k}: fusorigin+/caller+ {tab[(k, True, True)]}, fusorigin+/caller- {tab[(k, True, False)]}, "
          f"fusorigin-/caller+ {tab[(k, False, True)]}", file=sys.stderr)
