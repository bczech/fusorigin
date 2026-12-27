# fusorigin events: HiFi vs ONT DNA for the same RNA calls.
# Usage: ont_vs_hifi.py hifi.tsv ont.tsv
import csv
import sys
import collections

def load(p):
    ev = {}
    for r in csv.DictReader((x for x in open(p) if not x.startswith("#")), delimiter="\t"):
        ev.setdefault(r["event"], []).append(r)
    return {(r["id"], r["chr_A"], r["pos_A"]): (e, rs[0]) for e, rs in ev.items() for r in rs}

h, o = load(sys.argv[1]), load(sys.argv[2])
seen, tab, dist = set(), collections.Counter(), []
for k, (e, rh) in h.items():
    if e in seen or k not in o:
        continue
    seen.add(e)
    ro = o[k][1]
    tab[(rh["class"], ro["class"])] += 1
    if rh["dna_type"] not in ("none", "chain") and ro["dna_type"] not in ("none", "chain"):
        d = max(abs(int(rh["dna_bp_A"]) - int(ro["dna_bp_A"])), abs(int(rh["dna_bp_B"]) - int(ro["dna_bp_B"])))
        dist.append(d)
        if d > 10:
            print("#FAR", rh["genes"], rh["dna_type"], ro["dna_type"], d, sep="\t")
    if rh["class"] != ro["class"]:
        print("#DIFF", rh["genes"], rh["class"], rh["dna_reads"], rh["normal_reads"], ro["class"], ro["dna_reads"], ro["normal_reads"], ro["flags"], sep="\t")
for k, v in sorted(tab.items()):
    print("#TAB", *k, v, sep="\t")
dist.sort()
print("#DIST", len(dist), "median", dist[len(dist) // 2], "<=10bp", sum(d <= 10 for d in dist), "max", dist[-1])
