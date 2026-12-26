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


def _lost_side(aln, j):
    """Side of j that is not covered by this alignment: "right" if the alignment ends at j, else "left"."""
    return "right" if abs(aln.reference_end - j) <= abs(aln.reference_start - j) else "left"


def _fits(lost, side_a, side_b):
    return (lost[0] is None or lost[0] == side_a) and (lost[1] is None or lost[1] == side_b)


def _deletion_hit(q, A, win_a, win_b, lost, min_del):
    """Largest CIGAR deletion that leaves window A and lands in window B in the expected orientation."""
    best = None
    for a in A:
        if not win_a[0] == win_b[0] == a.reference_name:
            continue
        r = a.reference_start
        for op, n in a.cigartuples:
            if op == 2 and n >= min_del and (best is None or n > best[0]):
                for ja, jb, sides in ((r, r + n, ("right", "left")), (r + n, r, ("left", "right"))):
                    if _in(win_a, a.reference_name, ja) and _in(win_b, a.reference_name, jb) and _fits(lost, *sides):
                        best = (n, (q, ja, jb, a, a, 0, True))
                        break
            if op in REF_OPS:
                r += n
    return best[1] if best else None


def _split_hit(q, A, B, win_a, win_b, lost, min_del, max_insert):
    """Two alignments of one read, adjacent in the read, that join window A to window B."""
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
            if not (_in(win_a, a.reference_name, ja) and _in(win_b, b.reference_name, jb)):
                continue
            if _fits(lost, _lost_side(a, ja), _lost_side(b, jb)):
                return (q, ja, jb, a, b, max(gap, 0), False)
    return None


def med(cl, i):
    return int(statistics.median(j[i] for j in cl))


def _same_chain(x, y, tol):
    return len(x) == len(y) and all(a[0] == b[0] and abs(a[1] - b[1]) <= tol and abs(a[2] - b[2]) <= tol for a, b in zip(x, y, strict=True))


def chain_label(segs):
    """Readable chain description, e.g. chr5:1234567-1236012."""
    return "|".join(f"{c}:{s}-{e}" for c, s, e in segs) or None


def find_junctions(bam, win_a, win_b, lost=(None, None), min_mapq=20, min_del=1000, max_insert=1000, cluster_tol=50,
                   chain_tol=1000):
    """Junction evidence between windows A and B.

    lost gives the side of each RNA breakpoint lost from the transcript ("left", "right" or None); when known,
    only junctions in that orientation are counted. Returns the largest junction cluster (reads, breakpoints,
    insert size), all clusters, and the most common chain of intermediate segments for reads that reach both
    windows without a direct junction.
    """
    alns = defaultdict(lambda: ([], []))
    for k, (c, s, e) in enumerate((win_a, win_b)):
        for a in bam.fetch(c, s, e):
            if a.is_secondary or a.is_unmapped or a.is_duplicate or a.is_qcfail or a.mapping_quality < min_mapq:
                continue
            if a.reference_start < e and a.reference_end > s:
                alns[a.query_name][k].append(a)
    junctions = []  # (read, posA, posB, alnA, alnB, insert, is_deletion)
    for q, (A, B) in alns.items():
        if not A or not B:
            continue
        hit = _deletion_hit(q, A, win_a, win_b, lost, min_del) or _split_hit(q, A, B, win_a, win_b, lost, min_del, max_insert)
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
    chains = []  # [segments, [(alnA, alnB), ...]]
    for q, (A, B) in alns.items():
        if not A or not B or q in direct:
            continue
        segs = sa_segments(A[0])
        ia = [i for i, s in enumerate(segs) if s[2] == win_a[0] and s[3] < win_a[2] and s[4] > win_a[1]]
        ib = [i for i, s in enumerate(segs) if s[2] == win_b[0] and s[3] < win_b[2] and s[4] > win_b[1]]
        if not ia or not ib:
            continue
        i, j = min(((i, j) for i in ia for j in ib), key=lambda x: abs(x[0] - x[1]))
        mid = [s[2:] for s in segs[min(i, j) + 1:max(i, j)]]
        if not mid:
            continue
        for ch in chains:
            if _same_chain(ch[0], mid, chain_tol):
                ch[1].append((A[0], B[0]))
                break
        else:
            chains.append([mid, [(A[0], B[0])]])
    chain_segs, chain_reads = max(chains, key=lambda ch: len(ch[1])) if chains else ([], [])
    return {"reads": len(top), "pairs": [(j[3], j[4]) for j in top],
            "bp_a": med(top, 1) if top else None, "bp_b": med(top, 2) if top else None,
            "insert": med(top, 5) if top else None, "deletion_reads": sum(1 for j in top if j[6]),
            "clusters": [(med(cl, 1), med(cl, 2), len(cl)) for cl in clusters],
            "chain": chain_label(chain_segs), "chain_segments": chain_segs, "chain_reads": len(chain_reads),
            "chain_pairs": chain_reads, "chains": [(ch[0], len(ch[1])) for ch in chains]}


def normal_support(res_normal, res_tumour, jtype, tol=100, chain_tol=1000):
    """Normal reads supporting the tumour junction (same breakpoints within tol bp, or the same chain)."""
    if jtype == "chain":
        return sum(n for segs, n in res_normal["chains"] if _same_chain(segs, res_tumour["chain_segments"], chain_tol))
    return sum(n for a, b, n in res_normal["clusters"] if abs(a - res_tumour["bp_a"]) <= tol and abs(b - res_tumour["bp_b"]) <= tol)


def depth_at(bam, chrom, pos, min_mapq=20):
    """Reads covering pos (primary or supplementary, MAPQ >= min_mapq)."""
    n = 0
    for a in bam.fetch(chrom, max(0, pos - 1), pos + 1):
        if not (a.is_secondary or a.is_unmapped or a.is_duplicate or a.is_qcfail) and a.mapping_quality >= min_mapq \
                and a.reference_start <= pos < a.reference_end:
            n += 1
    return n


def junction_type(res, min_reads=3, min_insert=50):
    """direct, deletion, insertion, chain or none, from the output of find_junctions."""
    if res["reads"] >= min_reads:
        if res["deletion_reads"] * 2 >= res["reads"]:
            return "deletion"
        return "insertion" if (res["insert"] or 0) >= min_insert else "direct"
    if res["chain_reads"] >= min_reads:
        return "chain"
    return "none"
