#!/usr/bin/env python3
# Simulated fusion rearrangements: truth table, DNA templates (tumour, normal), RNA reads and fusion calls.
# Usage: sim_design.py genome.fa gencode.gtf.gz segdups.txt.gz outdir [seed]
import gzip
import random
import sys
from collections import defaultdict

import pysam

L = 50000
MIN_SEP = 1_000_000
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
COUNTS = {"translocation": 40, "inversion": 30, "deletion": 30, "deletion_small": 20, "duplication": 30,
          "insertion": 40, "chain": 40, "readthrough": 30, "rna_only": 30, "wrong_orientation": 30}
BALANCED = {"translocation", "inversion", "insertion", "chain"}
COMP = str.maketrans("ACGTN", "TGCAN")

genome, gtf, segdup_file, out = sys.argv[1:5]
rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
fa = pysam.FastaFile(genome)


def rc(s):
    return s.translate(COMP)[::-1]


def read_genes():
    tx = {}
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon" or f[0] not in CHROMS or 'Ensembl_canonical' not in f[8] or 'gene_type "protein_coding"' not in f[8]:
                continue
            name = f[8].split('gene_name "')[1].split('"')[0]
            tid = f[8].split('transcript_id "')[1].split('"')[0]
            t = tx.setdefault(name, {}).setdefault(tid, {"chrom": f[0], "strand": f[6], "exons": [], "mane": "MANE_Select" in f[8]})
            t["exons"].append((int(f[3]) - 1, int(f[4])))
    tx = {name: max(ts.values(), key=lambda t: (t["mane"], len(t["exons"]))) for name, ts in tx.items()}
    genes = []
    for name, t in tx.items():
        ex = sorted(t["exons"], reverse=t["strand"] == "-")
        if len(ex) < 4:
            continue
        introns = []
        for k in range(len(ex) - 1):
            lo, hi = (ex[k][1], ex[k + 1][0]) if t["strand"] == "+" else (ex[k + 1][1], ex[k][0])
            if hi - lo >= 2000:
                introns.append((k, lo + 500, hi - 500))
        if introns:
            genes.append({"name": name, "chrom": t["chrom"], "strand": t["strand"], "exons": ex, "introns": introns,
                          "lo": min(e[0] for e in ex), "hi": max(e[1] for e in ex)})
    return genes


def read_segdups():
    sd = defaultdict(list)
    with gzip.open(segdup_file, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            sd[f[1]].append((int(f[2]), int(f[3])))
    return sd


GENES = read_genes()
BY_CHROM = defaultdict(list)
for g in GENES:
    BY_CHROM[g["chrom"]].append(g)
for c in BY_CHROM:
    BY_CHROM[c].sort(key=lambda g: g["lo"])
SEGDUPS = read_segdups()
USED = defaultdict(list)
CLEN = {c: fa.get_reference_length(c) for c in CHROMS}


def in_segdup(c, p, pad=1000):
    return any(lo - pad <= p <= hi + pad for lo, hi in SEGDUPS.get(c, ()))


def free(c, *ps):
    for p in ps:
        if p < L + 1000 or p > CLEN[c] - L - 1000 or any(abs(p - u) < MIN_SEP for u in USED[c]):
            return False
        if "N" in fa.fetch(c, p - L, p + L).upper():
            return False
    return True


def pick_bp(g):
    k, lo, hi = rng.choice(g["introns"])
    return k, rng.randrange(lo, hi)


def part(c, b, left, h, snps, flip):
    lo, hi = (b - L, b) if left else (b, b + L)
    s = hapseq(c, lo, hi, h, snps)
    return rc(s) if flip else s


def hapseq(c, lo, hi, h, snps):
    s = list(fa.fetch(c, lo, hi).upper())
    for p, (_, alt, hh) in snps.get(c, {}).items():
        if lo <= p < hi and hh == h:
            s[p - lo] = alt
    return "".join(s)


def five(g, b, h, snps):
    """Kept 5' part of partner A, in transcription orientation, ending at the breakpoint."""
    return part(g["chrom"], b, g["strand"] == "+", h, snps, g["strand"] == "-")


def three(g, b, h, snps):
    """Kept 3' part of partner B, in transcription orientation, starting at the breakpoint."""
    return part(g["chrom"], b, g["strand"] == "-", h, snps, g["strand"] == "-")


def exon_seq(g, exons, h, snps):
    s = "".join(hapseq(g["chrom"], lo, hi, h, snps) for lo, hi in exons) if g["strand"] == "+" else \
        "".join(rc(hapseq(g["chrom"], lo, hi, h, snps)) for lo, hi in exons)
    return s


def pair_translocation():
    while True:
        a, b = rng.sample(GENES, 2)
        if a["chrom"] == b["chrom"] or a["name"] == b["name"]:
            continue
        (ka, pa), (kb, pb) = pick_bp(a), pick_bp(b)
        if free(a["chrom"], pa) and free(b["chrom"], pb):
            return a, ka, pa, b, kb, pb


def pair_same_chrom(same_strand, a_upstream, dmin, dmax):
    for _ in range(200000):
        a = rng.choice(GENES)
        cands = [g for g in BY_CHROM[a["chrom"]] if g["name"] != a["name"] and (g["strand"] == a["strand"]) == same_strand
                 and abs(g["lo"] - a["lo"]) < dmax + 500000]
        if not cands:
            continue
        b = rng.choice(cands)
        (ka, pa), (kb, pb) = pick_bp(a), pick_bp(b)
        d = abs(pa - pb)
        if not dmin <= d <= dmax:
            continue
        if same_strand:
            downstream = (pb > pa) == (a["strand"] == "+")
            if downstream != a_upstream:
                continue
        if min(a["hi"], b["hi"]) > max(a["lo"], b["lo"]):
            continue
        if free(a["chrom"], pa, pb):
            return a, ka, pa, b, kb, pb
    raise RuntimeError("no pair found")


def pick_chain_segment():
    while True:
        c = rng.choice(CHROMS)
        n = rng.randrange(1000, 5001)
        lo = rng.randrange(L + 2000, CLEN[c] - L - n - 2000)
        if free(c, lo, lo + n) and not in_segdup(c, lo) and not in_segdup(c, lo + n):
            return c, lo, lo + n, rng.random() < 0.5


def add_snps(snps, c, lo, hi):
    p = lo
    while True:
        p += int(rng.expovariate(1 / 1000)) + 1
        if p >= hi:
            break
        ref = fa.fetch(c, p, p + 1).upper()
        if ref in "ACGT" and p not in snps[c]:
            snps[c][p] = (ref, rng.choice([x for x in "ACGT" if x != ref]), rng.randrange(2))


def rna_read(seq, junction):
    cut = int(min(len(seq) * 0.15, max(0, junction - 150)) * rng.random()) if rng.random() < 0.5 else 0
    out = []
    for ch in seq[cut:]:
        r = rng.random()
        if r < 0.003:
            out.append(rng.choice([x for x in "ACGT" if x != ch]))
        elif r < 0.004:
            continue
        elif r < 0.005:
            out.append(ch + rng.choice("ACGT"))
        else:
            out.append(ch)
    return "".join(out)


def main():
    events = []
    snps = defaultdict(dict)
    for kind, n in COUNTS.items():
        for i in range(n):
            if kind in ("translocation", "insertion", "chain", "rna_only", "wrong_orientation"):
                a, ka, pa, b, kb, pb = pair_translocation()
            elif kind == "inversion":
                a, ka, pa, b, kb, pb = pair_same_chrom(False, None, 1_000_000, 30_000_000)
            elif kind == "deletion":
                a, ka, pa, b, kb, pb = pair_same_chrom(True, True, 30000, 2_000_000)
            elif kind == "deletion_small":
                a, ka, pa, b, kb, pb = pair_same_chrom(True, True, 1500, 20000)
            elif kind == "duplication":
                a, ka, pa, b, kb, pb = pair_same_chrom(True, False, 10000, 1_000_000)
            else:
                a, ka, pa, b, kb, pb = pair_same_chrom(True, True, 1500, 300000)
            if kind == "readthrough":
                ka, kb = len(a["exons"]) - 2, 0
            USED[a["chrom"]].append(pa)
            USED[b["chrom"]].append(pb)
            e = {"event": f"S{len(events) + 1:03d}", "type": kind, "a": a, "b": b, "ka": ka, "kb": kb, "pa": pa, "pb": pb,
                 "ha": rng.randrange(2), "insert": "", "chain": None}
            e["hb"] = e["ha"] if a["chrom"] == b["chrom"] else rng.randrange(2)
            rearranged = kind not in ("readthrough", "rna_only")
            e["origin"] = ("somatic" if i % 2 == 0 else "germline") if rearranged else "none"
            if kind == "insertion":
                e["insert"] = "".join(rng.choice("ACGT") for _ in range(rng.randrange(50, 501)))
            if kind == "chain":
                c, lo, hi, flip = pick_chain_segment()
                USED[c] += [lo, hi]
                e["chain"] = (c, lo, hi, flip)
            events.append(e)
    intervals = defaultdict(list)
    for e in events:
        for c, p in ((e["a"]["chrom"], e["pa"]), (e["b"]["chrom"], e["pb"])):
            intervals[e["event"]].append((c, p - L, p + L))
        if e["chain"]:
            c, lo, hi, _ = e["chain"]
            intervals[e["event"]].append((c, lo - L, hi + L))
    for e in events:
        merged = []
        for c, lo, hi in sorted(intervals[e["event"]]):
            if merged and merged[-1][0] == c and lo <= merged[-1][2]:
                merged[-1] = (c, merged[-1][1], max(hi, merged[-1][2]))
            else:
                merged.append((c, lo, hi))
        e["wt"] = merged
        for c, lo, hi in merged:
            add_snps(snps, c, lo, hi)
    tum = open(f"{out}/tumour.fa", "w")
    nor = open(f"{out}/normal.fa", "w")
    for e in events:
        a, b, ha, hb = e["a"], e["b"], e["ha"], e["hb"]
        der1 = five(a, e["pa"], ha, snps) + e["insert"]
        if e["chain"]:
            c, lo, hi, flip = e["chain"]
            s = hapseq(c, lo, hi, rng.randrange(2), snps)
            der1 += rc(s) if flip else s
        der1 += three(b, e["pb"], hb, snps)
        der2 = five(b, e["pb"], hb, snps) + three(a, e["pa"], ha, snps)
        derived = {"wrong_orientation": [der2], "deletion": [der1], "deletion_small": [der1], "duplication": [der1]}.get(e["type"], [der1, der2])
        for fh, has in ((tum, e["origin"] != "none"), (nor, e["origin"] == "germline")):
            k = 0
            for c, lo, hi in e["wt"]:
                for h in (0, 1):
                    touched = any(c == g["chrom"] and lo <= p < hi and h == hh for g, p, hh in ((a, e["pa"], ha), (b, e["pb"], hb)))
                    if has and touched and e["type"] != "duplication":
                        continue
                    fh.write(f">{e['event']}_wt{k}\n{hapseq(c, lo, hi, h, snps)}\n")
                    k += 1
            if has:
                for j, s in enumerate(derived):
                    fh.write(f">{e['event']}_der{j + 1}\n{s}\n")
    tum.close()
    nor.close()
    with open(f"{out}/rna.fq", "w") as rq, open(f"{out}/calls.tsv", "w") as cl, open(f"{out}/truth.tsv", "w") as tr:
        cl.write("id\tgenes\tchr1\tpos1\tchr2\tpos2\treads\tcaller\n")
        tr.write("event\ttype\torigin\tgenes\tchr_A\tbp_A\tstrand_A\tchr_B\tbp_B\tstrand_B\thap_A\thap_B\tinsert_bp\tchain\tsegdup\n")
        for e in events:
            a, b = e["a"], e["b"]
            ea, eb = a["exons"][:e["ka"] + 1], b["exons"][e["kb"] + 1:]
            tx5 = exon_seq(a, ea, e["ha"], snps)
            tx = tx5 + exon_seq(b, eb, e["hb"], snps)
            pos1 = ea[-1][1] if a["strand"] == "+" else ea[-1][0] + 1
            pos2 = eb[0][0] + 1 if b["strand"] == "+" else eb[0][1]
            names = []
            for k in range(rng.randrange(8, 21)):
                s = rna_read(tx, len(tx5))
                names.append(f"rna_{e['event']}_{k}")
                rq.write(f"@{names[-1]}\n{s}\n+\n{'?' * len(s)}\n")
            cl.write(f"{e['event']}\t{a['name']}::{b['name']}\t{a['chrom']}\t{pos1}\t{b['chrom']}\t{pos2}\t{','.join(names)}\tsim\n")
            ch = "" if not e["chain"] else f"{e['chain'][0]}:{e['chain'][1]}-{e['chain'][2]}:{'-' if e['chain'][3] else '+'}"
            sd = "yes" if in_segdup(a["chrom"], e["pa"]) or in_segdup(b["chrom"], e["pb"]) else "no"
            tr.write(f"{e['event']}\t{e['type']}\t{e['origin']}\t{a['name']}::{b['name']}\t{a['chrom']}\t{e['pa']}\t{a['strand']}\t"
                     f"{b['chrom']}\t{e['pb']}\t{b['strand']}\t{e['ha']}\t{e['hb']}\t{len(e['insert'])}\t{ch}\t{sd}\n")
    with open(f"{out}/snps_truth.tsv", "w") as fh:
        for c in snps:
            for p, (ref, alt, h) in sorted(snps[c].items()):
                fh.write(f"{c}\t{p}\t{ref}\t{alt}\t{h}\n")


main()
