# Fusion provenance v3: gene-aware DNA search windows, clustered DNA junctions, haplotype of RNA and DNA support.
import sys
import gzip
import collections
import statistics
import pysam

fus_tsv, reads_tsv, vcf_fn, rna_bam_fn, dna_bam_fn, gtf_fn, out_fn = sys.argv[1:8]
RNA_WIN, CAP, PAD, TOL, CL, EXT = 150000, 500000, 1000, 10, 50, 200000

fusions = []
with open(fus_tsv) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        d = dict(zip(hdr, line.rstrip("\n").split("\t")))
        d["pos1"], d["pos2"] = int(d["pos1"]), int(d["pos2"])
        fusions.append(d)
chroms = {f["chr1"] for f in fusions} | {f["chr2"] for f in fusions}

genes = collections.defaultdict(lambda: {"exons": []})
with gzip.open(gtf_fn, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        v = line.split("\t", 9)
        if v[2] != "exon" or v[0] not in chroms:
            continue
        gid = v[8].split('gene_id "', 1)[1].split('"', 1)[0]
        g = genes[gid]
        g["chrom"] = v[0]
        g["exons"].append((int(v[3]) - 1, int(v[4])))
by_chrom = collections.defaultdict(list)
for gid, g in genes.items():
    g["start"] = min(s for s, _ in g["exons"]); g["end"] = max(e for _, e in g["exons"])
    by_chrom[g["chrom"]].append(g)

def window(chrom, pos, search_right):
    """DNA search window from the RNA breakpoint towards the lost part of the gene (to gene end + 20 kb, capped)."""
    gs = [g for g in by_chrom.get(chrom, []) if g["start"] - TOL <= pos <= g["end"] + TOL]
    if search_right:
        end = max([g["end"] for g in gs], default=pos) + EXT
        return pos - PAD, min(max(end, pos + RNA_WIN if not gs else end), pos + CAP)
    start = min([g["start"] for g in gs], default=pos) - EXT
    return max(min(start, pos - RNA_WIN if not gs else start), pos - CAP), pos + PAD

snps = collections.defaultdict(dict)
for rec in pysam.VariantFile(vcf_fn):
    s = rec.samples[0]
    if not s.phased or len(rec.alts or ()) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1:
        continue
    gt = s["GT"]
    if sorted(gt) != [0, 1] or "PS" not in s or s["PS"] is None:
        continue
    snps[rec.chrom][rec.pos - 1] = (rec.ref, rec.alts[0], s["PS"], 1 if gt[0] == 1 else 2)

def votes(aln, reg=None):
    c = collections.Counter()
    tab = snps.get(aln.reference_name)
    if not tab or aln.query_sequence is None or (reg and reg[0] != aln.reference_name):
        return c
    seq = aln.query_sequence
    for q, r in aln.get_aligned_pairs(matches_only=True):
        if r in tab and (reg is None or reg[1] <= r <= reg[2]):
            ref, alt, ps, hap_alt = tab[r]
            if seq[q] == alt:
                c[(ps, hap_alt)] += 1
            elif seq[q] == ref:
                c[(ps, 3 - hap_alt)] += 1
    return c

def call(c):
    if not c:
        return None
    by_ps = collections.defaultdict(collections.Counter)
    for (ps, h), n in c.items():
        by_ps[ps][h] += n
    ps, hc = max(by_ps.items(), key=lambda kv: sum(kv[1].values()))
    h, n = hc.most_common(1)[0]
    if n < 2 * (sum(hc.values()) - n):
        return None
    return ps, h, sum(hc.values())

def majority(calls):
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

def query_span(a):
    """Aligned interval in original read coordinates (hard clips included)."""
    cig = a.cigartuples
    lead = cig[0][1] if cig[0][0] in (4, 5) else 0
    alen = sum(n for op, n in cig if op in (0, 1, 7, 8))
    rlen = a.infer_read_length()
    s = lead if not a.is_reverse else rlen - lead - alen
    return s, s + alen

def sa_segments(a):
    """All alignments of a read (this one plus SA tag) as (qstart, qend, chrom, rstart, rend)."""
    segs = [query_span(a) + (a.reference_name, a.reference_start, a.reference_end)]
    if not a.has_tag("SA"):
        return segs
    for e in a.get_tag("SA").rstrip(";").split(";"):
        c, p, strand, cig = e.split(",")[:4]
        ops, num = [], ""
        for ch in cig:
            if ch.isdigit():
                num += ch
            else:
                ops.append((ch, int(num))); num = ""
        lead = ops[0][1] if ops[0][0] in "SH" else 0
        alen = sum(n for op, n in ops if op in "MI=X")
        rlen = sum(n for op, n in ops if op in "MIS=XH")
        rspan = sum(n for op, n in ops if op in "MDN=X")
        qs = lead if strand == "+" else rlen - lead - alen
        segs.append((qs, qs + alen, c, int(p) - 1, int(p) - 1 + rspan))
    return sorted(set(segs))

def junction_end(a, leaving):
    """Reference coordinate where the read leaves (leaving=True) or enters this segment, in read order."""
    if leaving:
        return a.reference_start if a.is_reverse else a.reference_end
    return a.reference_end if a.is_reverse else a.reference_start

reads_of = collections.defaultdict(set)
for line in open(reads_tsv):
    i, n = line.rstrip("\n").split("\t"); reads_of[i].add(n)
rna_alns = collections.defaultdict(list)
for a in pysam.AlignmentFile(rna_bam_fn).fetch(until_eof=True):
    if not a.is_unmapped and not a.is_secondary:
        rna_alns[a.query_name].append(a)
dna = pysam.AlignmentFile(dna_bam_fn)

def side_of(a, f):
    for k, (c, p) in enumerate(((f["chr1"], f["pos1"]), (f["chr2"], f["pos2"]))):
        if a.reference_name == c and a.reference_start - RNA_WIN <= p <= a.reference_end + RNA_WIN:
            return k
    return None

cols = ["id", "genes", "conf", "rc", "rna_reads_found",
        "rna_A_ps", "rna_A_hap", "rna_A_n", "rna_A_agree", "rna_B_ps", "rna_B_hap", "rna_B_n", "rna_B_agree",
        "dna_sv_reads", "dna_A_ps", "dna_A_hap", "dna_A_n", "dna_B_ps", "dna_B_hap", "dna_B_n", "dna_bridging_reads",
        "het_snps_A", "het_snps_B", "dist", "conc_A", "conc_B",
        "win_A", "win_B", "dna_split_any", "dna_clusters", "dna_bp_A", "dna_bp_B", "rna_dna_dist_A", "rna_dna_dist_B", "dna_chain_reads", "dna_chain", "dna_insert_bp", "dna_deletion_type"]
with open(out_fn, "w") as o:
    o.write("\t".join(cols) + "\n")
    for f in fusions:
        bps = ((f["chr1"], f["pos1"]), (f["chr2"], f["pos2"]))
        calls = {0: [], 1: []}; lefts = {0: [], 1: []}; found = 0
        regs = []
        for k, (c, p) in enumerate(bps):
            lo, hi = p - RNA_WIN, p + RNA_WIN
            oc, op = bps[1 - k]
            if oc == c:
                mid = (p + op) // 2
                lo, hi = (lo, min(hi, mid)) if p < op else (max(lo, mid), hi)
            regs.append((c, lo, hi))
        for n in reads_of[f["id"]]:
            al = rna_alns.get(n, [])
            found += bool(al)
            per_side = {0: collections.Counter(), 1: collections.Counter()}
            for a in al:
                for k in (0, 1):
                    per_side[k] += votes(a, regs[k])
                    c, p = bps[k]
                    if a.reference_name != c:
                        continue
                    edges = [(abs(be - p), True) for _, be in a.get_blocks()] + [(abs(bs - p), False) for bs, _ in a.get_blocks()]
                    d, is_end = min(edges)
                    if d <= 1000:
                        lefts[k].append(is_end)
            for k in (0, 1):
                calls[k].append(call(per_side[k]))
        rA, rB = majority(calls[0]), majority(calls[1])
        # retained RNA segment lies left of the breakpoint -> lost sequence (and DNA junction) lies to the right
        wins = []
        for k, (c, p) in enumerate(bps):
            if lefts[k]:
                s, e = window(c, p, statistics.mean(lefts[k]) >= 0.5)
            else:
                s, e = p - RNA_WIN, p + RNA_WIN
            wins.append((c, max(0, s), e))
        alns = collections.defaultdict(lambda: ([], []))
        for k, (c, s, e) in enumerate(wins):
            for a in dna.fetch(c, s, e):
                if a.is_secondary or a.is_unmapped or a.mapping_quality < 20:
                    continue
                if a.reference_start < e and a.reference_end > s:
                    alns[a.query_name][k].append(a)
        junctions = []; inserts = {}
        for q, (A, B) in alns.items():
            if not A or not B:
                continue
            best = None
            # deletion-type fusions: one alignment with a long CIGAR deletion from window A into window B
            for a in A:
                r = a.reference_start
                for op, n in a.cigartuples:
                    if op == 2 and n >= 1000:
                        x, y = r, r + n
                        for ja, jb in ((x, y), (y, x)):
                            if wins[0][1] <= ja <= wins[0][2] and wins[1][1] <= jb <= wins[1][2] and wins[0][0] == wins[1][0] == a.reference_name:
                                best = (ja, jb, a, a)
                    if op in (0, 2, 3, 7, 8):
                        r += n
                if best:
                    break
            if best:
                junctions.append((q,) + best); inserts[q] = 0
                continue
            for a in A:
                for b in B:
                    if a is b or (a.reference_name == b.reference_name and abs(a.reference_start - b.reference_start) < 5000):
                        continue
                    (sa, ea), (sb, eb) = query_span(a), query_span(b)
                    first, second = (a, b) if sa <= sb else (b, a)
                    gap = abs((sb if sa <= sb else sa) - (ea if sa <= sb else eb))
                    if gap > 1000:
                        continue
                    ja, jb = junction_end(first, True), junction_end(second, False)
                    if first is b:
                        ja, jb = jb, ja
                    if not (wins[0][1] <= ja <= wins[0][2] and wins[1][1] <= jb <= wins[1][2]):
                        continue
                    best = (ja, jb, a, b); inserts[q] = gap
                    break
                if best:
                    break
            if best:
                junctions.append((q,) + best)
        direct = {j[0] for j in junctions}
        chains = collections.defaultdict(list)
        for q, (A, B) in alns.items():
            if not A or not B or q in direct:
                continue
            segs = sa_segments(A[0])
            inw = lambda sg, w: sg[2] == w[0] and sg[3] < w[2] and sg[4] > w[1]
            iA = [i for i, sg in enumerate(segs) if inw(sg, wins[0])]
            iB = [i for i, sg in enumerate(segs) if inw(sg, wins[1])]
            if not iA or not iB:
                continue
            i, j = min(((i, j) for i in iA for j in iB), key=lambda x: abs(x[0] - x[1]))
            mid = segs[min(i, j) + 1:max(i, j)]
            if not mid:
                continue
            key = tuple(f"{sg[2]}:{sg[3] // 10000 * 10}kb({(sg[4] - sg[3]) / 1000:.1f}kb)" for sg in mid)
            chains[key].append(q)
        top_chain = max(chains.items(), key=lambda kv: len(kv[1])) if chains else ((), [])
        clusters = []
        for j in sorted(junctions, key=lambda x: x[1]):
            for cl in clusters:
                if abs(j[1] - cl[0][1]) <= CL and abs(j[2] - cl[0][2]) <= CL:
                    cl.append(j); break
            else:
                clusters.append([j])
        clusters.sort(key=len, reverse=True)
        top = clusters[0] if clusters else []
        if len(top) >= 3 or len(top_chain[1]) < 3:
            pairs = [(j[3], j[4]) for j in top]
        else:
            pairs = [(alns[q][0][0], alns[q][1][0]) for q in top_chain[1]]
        dA = majority([call(votes(a)) for a, _ in pairs]); dB = majority([call(votes(b)) for _, b in pairs])
        bridging = sum(1 for a, b in pairs if call(votes(a)) and call(votes(b)))
        bpA = int(statistics.median(j[1] for j in top)) if top else None
        bpB = int(statistics.median(j[2] for j in top)) if top else None
        nA = sum(1 for p in snps.get(f["chr1"], {}) if abs(p - f["pos1"]) <= RNA_WIN)
        nB = sum(1 for p in snps.get(f["chr2"], {}) if abs(p - f["pos2"]) <= RNA_WIN)
        row = [f["id"], f["genes"], f["conf"], f["rc"], found,
               rA[0], rA[1], rA[2], rA[3], rB[0], rB[1], rB[2], rB[3],
               len(top), dA[0], dA[1], dA[2], dB[0], dB[1], dB[2], bridging, nA, nB,
               "inter" if f["chr1"] != f["chr2"] else abs(f["pos1"] - f["pos2"]),
               conc(rA, dA), conc(rB, dB),
               f"{wins[0][0]}:{wins[0][1]}-{wins[0][2]}", f"{wins[1][0]}:{wins[1][1]}-{wins[1][2]}",
               len(junctions), sum(1 for cl in clusters if len(cl) >= 3), bpA, bpB,
               None if bpA is None else abs(bpA - f["pos1"]), None if bpB is None else abs(bpB - f["pos2"]),
               len(top_chain[1]), "|".join(top_chain[0]) or None,
               int(statistics.median(inserts[j[0]] for j in top)) if top else None,
               sum(1 for j in top if j[3] is j[4])]
        o.write("\t".join("NA" if x is None else (f"{x:.2f}" if isinstance(x, float) else str(x)) for x in row) + "\n")
print("done", out_fn)
