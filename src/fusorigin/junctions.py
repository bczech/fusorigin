"""DNA junction evidence between two breakpoint windows: split reads, long deletions, templated insertions, chains."""
import statistics
from collections import defaultdict

QUERY_OPS = (0, 1, 7, 8)  # M I = X
REF_OPS = (0, 2, 3, 7, 8)  # M D N = X


def query_span(aln):
    """Aligned interval in original read coordinates (clips included)."""
    cig = aln.cigartuples
    lead = cig[0][1] if cig[0][0] in (4, 5) else 0
    alen = sum(n for op, n in cig if op in QUERY_OPS)
    rlen = aln.infer_read_length()
    s = lead if not aln.is_reverse else rlen - lead - alen
    return s, s + alen


def parse_cigar(cig):
    """CIGAR string to a list of (operation, length)."""
    ops, num = [], ""
    for ch in cig:
        if ch.isdigit():
            num += ch
        else:
            ops.append((ch, int(num)))
            num = ""
    return ops


def sa_segments(aln):
    """All alignments of a read (this record plus its SA tag) as (qstart, qend, chrom, rstart, rend), in read order."""
    segs = [query_span(aln) + (aln.reference_name, aln.reference_start, aln.reference_end)]
    if aln.has_tag("SA"):
        for e in aln.get_tag("SA").rstrip(";").split(";"):
            c, p, strand, cig = e.split(",")[:4]
            ops = parse_cigar(cig)
            lead = ops[0][1] if ops[0][0] in "SH" else 0
            alen = sum(n for op, n in ops if op in "MI=X")
            rlen = sum(n for op, n in ops if op in "MIS=XH")
            rspan = sum(n for op, n in ops if op in "MDN=X")
            qs = lead if strand == "+" else rlen - lead - alen
            segs.append((qs, qs + alen, c, int(p) - 1, int(p) - 1 + rspan))
    return sorted(set(segs))


def junction_end(aln, leaving):
    """Reference coordinate where the read leaves (leaving=True) or enters this alignment, in read order."""
    if leaving:
        return aln.reference_start if aln.is_reverse else aln.reference_end
    return aln.reference_end if aln.is_reverse else aln.reference_start


def _in(win, chrom, pos):
    return chrom == win[0] and win[1] <= pos <= win[2]


def find_junctions(bam, win_a, win_b, min_mapq=20, min_del=1000, max_insert=1000, cluster_tol=50):
    """Junction evidence between windows A and B.

    Returns a dict with the largest junction cluster (reads, breakpoints, insert size, type) and the most
    common multi-segment chain for reads that reach both windows without a direct junction.
    """
    alns = defaultdict(lambda: ([], []))
    for k, (c, s, e) in enumerate((win_a, win_b)):
        for a in bam.fetch(c, s, e):
            if a.is_secondary or a.is_unmapped or a.mapping_quality < min_mapq:
                continue
            if a.reference_start < e and a.reference_end > s:
                alns[a.query_name][k].append(a)
    junctions = []  # (read, posA, posB, alnA, alnB, insert, is_deletion)
    for q, (A, B) in alns.items():
        if not A or not B:
            continue
        hit = None
        for a in A:  # deletion-type: one alignment with a long deletion from A into B
            r = a.reference_start
            for op, n in a.cigartuples:
                if op == 2 and n >= min_del and win_a[0] == win_b[0] == a.reference_name:
                    for ja, jb in ((r, r + n), (r + n, r)):
                        if _in(win_a, a.reference_name, ja) and _in(win_b, a.reference_name, jb):
                            hit = (q, ja, jb, a, a, 0, True)
                if op in REF_OPS:
                    r += n
            if hit:
                break
        if not hit:
            for a in A:
                for b in B:
                    if (a.reference_start, a.flag, a.cigarstring) == (b.reference_start, b.flag, b.cigarstring):
                        continue  # the same alignment fetched from both windows
                    (sa, ea), (sb, eb) = query_span(a), query_span(b)
                    first, second = (a, b) if sa <= sb else (b, a)
                    gap = (sb - ea) if sa <= sb else (sa - eb)
                    if abs(gap) > max_insert:
                        continue
                    ja, jb = junction_end(first, True), junction_end(second, False)
                    if first is b:
                        ja, jb = jb, ja
                    if a.reference_name == b.reference_name and abs(ja - jb) < min_del:
                        continue  # small indel-sized jump, not a rearrangement
                    if _in(win_a, a.reference_name, ja) and _in(win_b, b.reference_name, jb):
                        hit = (q, ja, jb, a, b, max(gap, 0), False)
                        break
                if hit:
                    break
        if hit:
            junctions.append(hit)
    clusters = []
    for j in sorted(junctions, key=lambda x: x[1]):
        for cl in clusters:
            if abs(j[1] - cl[0][1]) <= cluster_tol and abs(j[2] - cl[0][2]) <= cluster_tol:
                cl.append(j)
                break
        else:
            clusters.append([j])
    clusters.sort(key=len, reverse=True)
    top = clusters[0] if clusters else []
    direct = {j[0] for j in junctions}
    chains = defaultdict(list)
    for q, (A, B) in alns.items():
        if not A or not B or q in direct:
            continue
        segs = sa_segments(A[0])
        ia = [i for i, s in enumerate(segs) if s[2] == win_a[0] and s[3] < win_a[2] and s[4] > win_a[1]]
        ib = [i for i, s in enumerate(segs) if s[2] == win_b[0] and s[3] < win_b[2] and s[4] > win_b[1]]
        if not ia or not ib:
            continue
        i, j = min(((i, j) for i in ia for j in ib), key=lambda x: abs(x[0] - x[1]))
        mid = segs[min(i, j) + 1:max(i, j)]
        if mid:
            key = tuple(f"{s[2]}:{s[3] // 10000 * 10}kb({(s[4] - s[3]) / 1000:.1f}kb)" for s in mid)
            chains[key].append((A[0], B[0]))
    chain_key, chain_reads = max(chains.items(), key=lambda kv: len(kv[1])) if chains else ((), [])
    res = {"n_any": len(junctions), "n_clusters3": sum(1 for cl in clusters if len(cl) >= 3),
           "reads": len(top), "pairs": [(j[3], j[4]) for j in top],
           "bp_a": int(statistics.median(j[1] for j in top)) if top else None,
           "bp_b": int(statistics.median(j[2] for j in top)) if top else None,
           "insert": int(statistics.median(j[5] for j in top)) if top else None,
           "deletion_reads": sum(1 for j in top if j[6]),
           "chain": "|".join(chain_key) or None, "chain_reads": len(chain_reads), "chain_pairs": chain_reads}
    return res


def junction_type(res, min_reads=3, min_insert=50):
    """direct, deletion, insertion, chain or none, from the output of find_junctions."""
    if res["reads"] >= min_reads:
        if res["deletion_reads"] * 2 >= res["reads"]:
            return "deletion"
        return "insertion" if (res["insert"] or 0) >= min_insert else "direct"
    if res["chain_reads"] >= min_reads:
        return "chain"
    return "none"
