# For each fusion: assign RNA fusion reads and DNA SV-spanning reads to phased haplotypes on both sides.
import sys
import collections
import pysam

fus_tsv, reads_tsv, vcf_fn, rna_bam_fn, dna_bam_fn, out_fn = sys.argv[1:7]
WIN = int(sys.argv[7]) if len(sys.argv) > 7 else 150000

snps = collections.defaultdict(dict)  # chr -> pos0 -> (ref, alt, ps, hap_of_alt)
for rec in pysam.VariantFile(vcf_fn):
    s = rec.samples[0]
    if not s.phased or len(rec.alts or ()) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
        continue
    gt = s["GT"]
    if sorted(gt) != [0, 1] or "PS" not in s or s["PS"] is None:
        continue
    snps[rec.chrom][rec.pos - 1] = (rec.ref, rec.alts[0], s["PS"], 1 if gt[0] == 1 else 2)

def votes(aln):
    """Return Counter of (ps, hap) supported by the alignment's bases at phased SNPs."""
    c = collections.Counter()
    tab = snps.get(aln.reference_name)
    if not tab or aln.query_sequence is None:
        return c
    seq = aln.query_sequence
    for q, r in aln.get_aligned_pairs(matches_only=True):
        if r in tab:
            ref, alt, ps, hap_alt = tab[r]
            b = seq[q]
            if b == alt:
                c[(ps, hap_alt)] += 1
            elif b == ref:
                c[(ps, 3 - hap_alt)] += 1
    return c

def call(c):
    """Collapse votes to (ps, hap, n_informative) using the best-supported phase set."""
    if not c:
        return None
    by_ps = collections.defaultdict(collections.Counter)
    for (ps, h), n in c.items():
        by_ps[ps][h] += n
    ps, hc = max(by_ps.items(), key=lambda kv: sum(kv[1].values()))
    h, n = hc.most_common(1)[0]
    if n < 2 * (sum(hc.values()) - n) or n < 1:
        return None
    return ps, h, sum(hc.values())

def side_of(aln, f):
    for k, (c, p) in enumerate(((f["chr1"], f["pos1"]), (f["chr2"], f["pos2"]))):
        if aln.reference_name == c and aln.reference_start - WIN <= p <= aln.reference_end + WIN:
            return k
    return None

hdr = None; fusions = []
for line in open(fus_tsv):
    v = line.rstrip("\n").split("\t")
    if hdr is None:
        hdr = v; continue
    d = dict(zip(hdr, v)); d["pos1"] = int(d["pos1"]); d["pos2"] = int(d["pos2"]); fusions.append(d)
reads_of = collections.defaultdict(set)
for line in open(reads_tsv):
    i, n = line.rstrip("\n").split("\t"); reads_of[i].add(n)

rna = pysam.AlignmentFile(rna_bam_fn)
rna_alns = collections.defaultdict(list)
for a in rna.fetch(until_eof=True):
    if not a.is_unmapped and not a.is_secondary:
        rna_alns[a.query_name].append(a)
dna = pysam.AlignmentFile(dna_bam_fn)

def majority(calls):
    """Majority haplotype within the most common phase set and its agreement fraction."""
    calls = [x for x in calls if x]
    if not calls:
        return None, None, 0, None
    ps = collections.Counter(x[0] for x in calls).most_common(1)[0][0]
    hs = collections.Counter(x[1] for x in calls if x[0] == ps)
    h, n = hs.most_common(1)[0]
    return ps, h, sum(hs.values()), n / sum(hs.values())

def conc(r, d):
    if r[0] is None or d[0] is None or r[0] != d[0]:
        return None
    return "yes" if r[1] == d[1] else "no"

with open(out_fn, "w") as o:
    cols = ["id", "genes", "conf", "rc", "rna_reads_found",
            "rna_A_ps", "rna_A_hap", "rna_A_n", "rna_A_agree", "rna_B_ps", "rna_B_hap", "rna_B_n", "rna_B_agree",
            "dna_sv_reads", "dna_A_ps", "dna_A_hap", "dna_A_n", "dna_B_ps", "dna_B_hap", "dna_B_n", "dna_bridging_reads",
            "het_snps_A", "het_snps_B", "dist", "conc_A", "conc_B"]
    o.write("\t".join(cols) + "\n")
    for f in fusions:
        calls = {0: [], 1: []}; found = 0
        for n in reads_of[f["id"]]:
            al = rna_alns.get(n, [])
            if al:
                found += 1
            per_side = {0: collections.Counter(), 1: collections.Counter()}
            for a in al:
                k = side_of(a, f)
                if k is not None:
                    per_side[k] += votes(a)
            for k in (0, 1):
                calls[k].append(call(per_side[k]))
        rA = majority(calls[0]); rB = majority(calls[1])
        # DNA reads with alignments in both breakpoint windows (split reads across the SV)
        segs = collections.defaultdict(lambda: {0: collections.Counter(), 1: collections.Counter(), "hit": set(), "split": False})
        bps = ((f["chr1"], f["pos1"]), (f["chr2"], f["pos2"]))
        for k, (c, p) in enumerate(bps):
            oc, op = bps[1 - k]
            for a in dna.fetch(c, max(0, p - WIN), p + WIN):
                if a.is_secondary or a.is_unmapped or a.mapping_quality < 20:
                    continue
                s = segs[a.query_name]
                s["hit"].add(k)
                s[k] += votes(a)
                if a.has_tag("SA"):
                    for e in a.get_tag("SA").rstrip(";").split(";"):
                        sc, sp = e.split(",")[0], int(e.split(",")[1])
                        far = sc != a.reference_name or abs(sp - a.reference_start) > 5000
                        if far and sc == oc and abs(sp - op) <= WIN:
                            s["split"] = True
        sv = {q: s for q, s in segs.items() if s["split"]}
        dA = majority([call(s[0]) for s in sv.values()]); dB = majority([call(s[1]) for s in sv.values()])
        bridging = sum(1 for s in sv.values() if call(s[0]) and call(s[1]))
        nA = sum(1 for p in snps.get(f["chr1"], {}) if abs(p - f["pos1"]) <= WIN)
        nB = sum(1 for p in snps.get(f["chr2"], {}) if abs(p - f["pos2"]) <= WIN)
        row = [f["id"], f["genes"], f["conf"], f["rc"], found,
               rA[0], rA[1], rA[2], rA[3], rB[0], rB[1], rB[2], rB[3],
               len(sv), dA[0], dA[1], dA[2], dB[0], dB[1], dB[2], bridging, nA, nB,
               "inter" if f["chr1"] != f["chr2"] else abs(f["pos1"] - f["pos2"]),
               conc(rA, dA), conc(rB, dB)]
        o.write("\t".join("NA" if x is None else (f"{x:.2f}" if isinstance(x, float) else str(x)) for x in row) + "\n")
print("done")
