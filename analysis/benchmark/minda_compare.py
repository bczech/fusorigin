# fusorigin DNA junctions vs Minda ensemble somatic SVs (Severus paper, >=4 callers and >=2 technologies).
# Usage: minda_compare.py fusorigin_results_dir minda_vcf_dir
import csv
import re
import sys
import collections

res, mdir = sys.argv[1], sys.argv[2]


def minda(path):
    svs = []
    for line in open(path):
        if line[0] == "#" or not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 8:
            continue
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        t, p = info["SVTYPE"], int(f[1])
        if t == "BND":
            m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", f[4])
            svs.append((f[0], p, m.group(1), int(m.group(2)), t))
        elif t in ("DEL", "DUP", "INV"):
            svs.append((f[0], p, f[0], p + abs(int(info["SVLEN"])), t))
    return svs


tab = collections.Counter()
for line in ("H1437", "H2009", "HCC1395", "HCC1937", "HCC1954"):
    svs = minda(f"{mdir}/{line}.minda_4_2.vcf")
    seen = set()
    for r in csv.DictReader((x for x in open(f"{res}/{line}.tsv") if not x.startswith("#")), delimiter="\t"):
        if r["event"] in seen:
            continue
        if r["dna_type"] in ("none", "chain"):
            if r["dna_type"] == "none":
                wa, wb = [(w.rsplit(":", 1)[0], *map(int, w.rsplit(":", 1)[1].split("-"))) for w in (r["window_A"], r["window_B"])]
                span = abs(int(r["pos_A"]) - int(r["pos_B"])) if r["chr_A"] == r["chr_B"] else None
                joins = any(any(x[0] == u[0] and u[1] <= x[1] <= u[2] and y[0] == v[0] and v[1] <= y[1] <= v[2]
                                and not (span and x[0] == y[0] and abs(x[1] - y[1]) < 0.5 * span)
                                for x, y in (((c1, p1), (c2, p2)), ((c2, p2), (c1, p1))))
                            for c1, p1, c2, p2, t in svs for u, v in ((wa, wb),))
                tab[("none", "n")] += 1
                tab[("none", "joined")] += joins
                if joins:
                    print("#NOJ_JOINED", line, r["genes"], r["flags"], sep="\t")
            seen.add(r["event"])
            continue
        seen.add(r["event"])
        a, b = (r["chr_A"], int(r["dna_bp_A"])), (r["chr_B"], int(r["dna_bp_B"]))
        best = None
        for c1, p1, c2, p2, t in svs:
            for x, y in ((a, b), (b, a)):
                if (x[0], y[0]) == (c1, c2):
                    d = max(abs(x[1] - p1), abs(y[1] - p2))
                    best = d if best is None or d < best else best
        o = r["origin"]
        tab[(o, "n")] += 1
        tab[(o, "10bp")] += best is not None and best <= 10
        tab[(o, "500bp")] += best is not None and best <= 500
        print(line, r["genes"], o, r["dna_type"], best, sep="\t")
print(f"#MINDA\tno_junction\tn={tab[('none', 'n')]}\twindows joined by an ensemble SV={tab[('none', 'joined')]}")
for o in ("somatic", "germline", "ambiguous"):
    print(f"#MINDA\t{o}\tn={tab[(o, 'n')]}\twithin 10 bp={tab[(o, '10bp')]}\twithin 500 bp={tab[(o, '500bp')]}")
