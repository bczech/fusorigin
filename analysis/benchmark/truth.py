# Truth fusions (SK-BR-3, HCC1395) vs fusorigin output (gene names, or both breakpoints within 10 kb with one shared gene); HCC1395 DNA junctions vs SEQC2 high-confidence SVs.
# Usage: truth.py fusorigin_results_dir analysis/truth
import csv
import sys
import collections

ALIAS = {"PLDN": "BLOC1S6", "WDR67": "TBC1D31", "KIAA1303": "RPTOR", "C15orf57": "CCDC32", "TROVE2": "RO60", "NOTCH2NL": "NOTCH2NLA"}
TOL = 10000
res, truth_dir = sys.argv[1], sys.argv[2]
norm = lambda g: ALIAS.get(g, g)


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5
    return ((c - h) / d, (c + h) / d)


def fisher_greater(a, b, c, d):
    from math import comb
    n1, n2, k = a + b, c + d, a + c
    tot = comb(n1 + n2, k)
    return sum(comb(n1, x) * comb(n2, k - x) for x in range(a, min(n1, k) + 1)) / tot


def rows(line):
    out = []
    for r in csv.DictReader((x for x in open(f"{res}/{line}.tsv") if not x.startswith("#")), delimiter="\t"):
        r["gs"] = {norm(g) for g in r["genes"].split(",")}
        r["bp"] = (r["chr_A"], int(r["pos_A"]), r["chr_B"], int(r["pos_B"]))
        out.append(r)
    return out


def truth(fn):
    t = collections.OrderedDict()
    for r in csv.DictReader(open(fn), delimiter="\t"):
        g = (norm(r["gene5"]), norm(r["gene3"]))
        e = t.setdefault(frozenset(g), {"genes": g, "coords": [], "src": set()})
        e["src"].add(r["source"].split(" (")[0].split(";")[0])
        if r["pos5"] not in ("NA", "") and r["pos3"] not in ("NA", "") and r["build"].startswith("GRCh38"):
            e["coords"].append((r["chr5"], int(r["pos5"]), r["chr3"], int(r["pos3"])))
    return t


def match(c, t):
    a, b = t["genes"]
    if a != b and a in c["gs"] and b in c["gs"]:
        return True
    if not (t["genes"][0] in c["gs"] or t["genes"][1] in c["gs"]):
        return False
    for c5, p5, c3, p3 in t["coords"]:
        for x in (c["bp"], (c["bp"][2], c["bp"][3], c["bp"][0], c["bp"][1])):
            if x[0] == c5 and abs(x[1] - p5) <= TOL and x[2] == c3 and abs(x[3] - p3) <= TOL:
                return True
    return False


for line, fn in (("SKBR3", "skbr3_fusions.tsv"), ("HCC1395", "hcc1395_fusions.tsv")):
    rs, tr = rows(line), truth(f"{truth_dir}/{fn}")
    st = collections.Counter()
    for t in tr.values():
        h = [c for c in rs if match(c, t)]
        s = "DNA" if any(c["class"] != "no_dna_junction" for c in h) else "noDNA" if h else "missed"
        st[s] += 1
        print(line, "-".join(t["genes"]), s, ",".join(sorted({c["class"] for c in h})), sep="\t")
    ev = {}
    for c in rs:
        e = ev.setdefault(c["event"], {"dna": False, "truth": False})
        e["dna"] |= c["class"] != "no_dna_junction"
        e["truth"] |= any(match(c, t) for t in tr.values())
    d = collections.Counter((e["dna"], e["truth"]) for e in ev.values())
    print(f"#TRUTH\t{line}\tn={len(tr)}\tdetected_DNA={st['DNA']}\tdetected_noDNA={st['noDNA']}\tmissed={st['missed']}")
    a_, b_ = d[(True, True)], d[(True, False)]
    c_, d_ = d[(False, True)], d[(False, False)]
    ci1, ci2 = wilson(a_, a_ + b_), wilson(c_, c_ + d_)
    print(f"#STAT\t{line}\tjunction {a_}/{a_ + b_} CI {ci1[0]:.2f}-{ci1[1]:.2f}\tno junction {c_}/{c_ + d_} CI {ci2[0]:.2f}-{ci2[1]:.2f}"
          f"\tFisher one-sided p={fisher_greater(a_, b_, c_, d_):.2g}")
    print(f"#EVENTS\t{line}\tDNA events in truth {d[(True, True)]}/{d[(True, True)] + d[(True, False)]}"
          f"\tno-DNA events in truth {d[(False, True)]}/{d[(False, True)] + d[(False, False)]}")

hc = collections.defaultdict(list)
for r in csv.DictReader(open(f"{truth_dir}/hcc1395_sv_hc.tsv"), delimiter="\t"):
    hc[(r["chr1"], r["chr2"])].append((int(r["pos1"]), int(r["pos2"]), r["svtype"]))
seen, dists = set(), []
for c in rows("HCC1395"):
    if c["dna_type"] == "none" or c["event"] in seen:
        continue
    seen.add(c["event"])
    a, b = int(c["dna_bp_A"]), int(c["dna_bp_B"])
    best = None
    for (c1, c2), svs in hc.items():
        for p1, p2, t in svs:
            for x, y in (((c["chr_A"], a), (c["chr_B"], b)), ((c["chr_B"], b), (c["chr_A"], a))):
                if (x[0], y[0]) == (c1, c2):
                    dd = max(abs(x[1] - p1), abs(y[1] - p2))
                    best = dd if best is None or dd < best else best
    dists.append((c["genes"], c["origin"], c["dna_type"], best))
for g in dists:
    print("#SEQC2", *g, sep="\t")
som = [x for x in dists if x[1] == "somatic"]
near = lambda xs, k: sum(1 for x in xs if x[3] is not None and x[3] <= k)
print(f"#SEQC2SUM\tjunction events={len(dists)} (somatic {len(som)})\twithin 10 bp: {near(dists, 10)} (somatic {near(som, 10)})"
      f"\twithin 1 kb: {near(dists, 1000)} (somatic {near(som, 1000)})")

