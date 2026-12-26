"""Per-fusion origin: DNA junction in tumour (and normal), event type, haplotype, classification."""
import statistics
from collections import Counter

from .annotation import search_window
from .junctions import depth_at, find_junctions, junction_type, normal_support
from .phasing import call, majority, concordance

RNA_WIN = 150000

COLUMNS = ["event", "isoforms", "id", "callers", "genes", "rna_reads", "chr_A", "pos_A", "chr_B", "pos_B", "window_A", "window_B",
           "dna_type", "dna_reads", "dna_bp_A", "dna_bp_B", "dna_dist_A", "dna_dist_B", "insert_bp", "chain", "chain_reads",
           "normal_reads", "normal_depth", "population_sv", "segdup", "origin",
           "rna_hap_A", "rna_hap_B", "dna_hap_A", "dna_hap_B", "dna_bridging_reads", "hap_concordance_A", "hap_concordance_B",
           "het_snps_A", "het_snps_B", "class", "flags"]


def _side_regions(f):
    """Region on each side used for RNA haplotype votes; for intrachromosomal pairs it stops halfway to the partner."""
    regs = []
    bps = ((f.chr1, f.pos1), (f.chr2, f.pos2))
    for k, (c, p) in enumerate(bps):
        lo, hi = p - RNA_WIN, p + RNA_WIN
        oc, op = bps[1 - k]
        if oc == c:
            mid = (p + op) // 2
            lo, hi = (lo, min(hi, mid)) if p < op else (max(lo, mid), hi)
        regs.append((c, lo, hi))
    return regs


def rna_evidence(f, rna_alns, snps):
    """Haplotype votes per side and which side of each breakpoint the retained RNA sequence lies on."""
    bps = ((f.chr1, f.pos1), (f.chr2, f.pos2))
    regs = _side_regions(f)
    calls, ends = {0: [], 1: []}, {0: [], 1: []}
    for name in f.reads:
        per_side = {0: Counter(), 1: Counter()}
        for a in rna_alns.get(name, ()):
            for k in (0, 1):
                per_side[k] += snps.votes(a, regs[k])
                c, p = bps[k]
                if a.reference_name != c:
                    continue
                blocks = a.get_blocks()
                edges = [(abs(be - p), True) for _, be in blocks] + [(abs(bs - p), False) for bs, _ in blocks]
                d, is_end = min(edges)
                if d <= 1000:
                    ends[k].append(is_end)
        for k in (0, 1):
            calls[k].append(call(per_side[k]))
    lost = []
    for k in (0, 1):
        if not ends[k]:
            lost.append(None)
        else:  # retained block ends at the breakpoint -> lost sequence (and the DNA junction) to the right
            lost.append("right" if statistics.mean(ends[k]) >= 0.5 else "left")
    return majority(calls[0]), majority(calls[1]), lost


def _hap(m):
    """phase_set:haplotype(reads), or None."""
    return None if m[0] is None else f"{m[0]}:{m[1]}({m[2]})"


def evaluate(f, rna_alns, tumour, normal, genes, snps, min_reads=3, pop=None, segdups=None, min_normal_depth=5):
    """One output row (dict keyed by COLUMNS, without event and isoforms) for fusion f."""
    rA, rB, lost = rna_evidence(f, rna_alns, snps)
    wa = search_window(genes, f.chr1, f.pos1, lost[0])
    wb = search_window(genes, f.chr2, f.pos2, lost[1])
    t = find_junctions(tumour, wa, wb, lost)
    jtype = junction_type(t, min_reads)
    junction = jtype in ("direct", "insertion", "deletion")
    bp_a, bp_b = (t["bp_a"], t["bp_b"]) if junction else (None, None)
    pairs = t["pairs"] if junction else t["chain_pairs"] if jtype == "chain" else []
    dA = majority([call(snps.votes(a, wa)) for a, _ in pairs])
    dB = majority([call(snps.votes(b, wb)) for _, b in pairs])
    bridging = sum(1 for a, b in pairs if call(snps.votes(a, wa)) and call(snps.votes(b, wb)))
    dna_reads = t["reads"] if jtype != "chain" else t["chain_reads"]
    n_reads = n_depth = origin = None
    if normal is not None and jtype != "none":
        n_reads = normal_support(find_junctions(normal, wa, wb, lost), t, jtype)
        da, db = (bp_a, bp_b) if junction else (f.pos1, f.pos2)
        n_depth = min(depth_at(normal, f.chr1, da), depth_at(normal, f.chr2, db))
        if n_reads >= 2:
            origin = "germline"
        elif n_reads == 1:
            origin = "ambiguous"
        else:
            origin = "somatic" if n_depth >= min_normal_depth else "unknown"
    pop_sv = sd = None
    if junction:
        if pop is not None and f.chr1 == f.chr2:
            pop_sv = pop.match(f.chr1, bp_a, bp_b)
        if segdups is not None:
            sd = segdups.status(f.chr1, bp_a, f.chr2, bp_b)
    if normal is None and (pop_sv or sd == "paralog_pair"):
        origin = "likely_germline"
    if jtype == "none":
        cls = "no_dna_junction"
    elif origin == "germline":
        cls = "germline_sv"
    elif origin == "likely_germline":
        cls = "likely_germline_sv"
    else:
        cls = "somatic_sv" if origin == "somatic" else "dna_supported"
    flags = []
    if jtype == "none" and any(lost):
        other = find_junctions(tumour, wa, wb)
        if other["reads"] >= min_reads:
            flags.append(f"other_orientation_junction:{other['reads']}")
    if jtype == "none" and f.chr1 == f.chr2 and abs(f.pos1 - f.pos2) < 300000:
        flags.append("readthrough_candidate")
    if jtype == "none" and (t["reads"] or t["chain_reads"]):
        flags.append("weak_dna")
    if origin == "unknown":
        flags.append("low_normal_depth")
    row = {"id": f.id, "callers": ",".join(sorted(f.callers)), "genes": f.genes, "rna_reads": f.rc,
           "chr_A": f.chr1, "pos_A": f.pos1, "chr_B": f.chr2, "pos_B": f.pos2,
           "window_A": f"{wa[0]}:{wa[1]}-{wa[2]}", "window_B": f"{wb[0]}:{wb[1]}-{wb[2]}",
           "dna_type": jtype, "dna_reads": dna_reads, "dna_bp_A": bp_a, "dna_bp_B": bp_b,
           "dna_dist_A": None if bp_a is None else abs(bp_a - f.pos1),
           "dna_dist_B": None if bp_b is None else abs(bp_b - f.pos2),
           "insert_bp": t["insert"] if junction else None, "chain": t["chain"] if jtype == "chain" else None,
           "chain_reads": t["chain_reads"], "normal_reads": n_reads, "normal_depth": n_depth,
           "population_sv": pop_sv, "segdup": sd, "origin": origin,
           "rna_hap_A": _hap(rA), "rna_hap_B": _hap(rB), "dna_hap_A": _hap(dA), "dna_hap_B": _hap(dB),
           "dna_bridging_reads": bridging, "hap_concordance_A": concordance(rA, dA), "hap_concordance_B": concordance(rB, dB),
           "het_snps_A": snps.count_near(f.chr1, f.pos1, RNA_WIN), "het_snps_B": snps.count_near(f.chr2, f.pos2, RNA_WIN),
           "class": cls, "flags": ",".join(flags) or None}
    return row


def _close(x, y, tol):
    return x[0] == y[0] and x[2] == y[2] and abs(x[1] - y[1]) <= tol and abs(x[3] - y[3]) <= tol


def _genes(r):
    return frozenset(g for g in r["genes"].split(",") if g not in ("N/A", "NA"))


def _junction_key(r):
    """Junction coordinates with the two ends in a fixed order, so A::B and B::A share a key."""
    a, b = (r["chr_A"], r["dna_bp_A"]), (r["chr_B"], r["dna_bp_B"])
    return min(a, b) + max(a, b)


def _matches(keys, key, r, tol):
    if key is None:
        return ("genes", _genes(r)) in keys
    if key[0] == "chain":
        return key in keys
    return any(k[0] == "junction" and _close(k[1:], key[1:], tol) for k in keys)


def group_events(rows, tol=100):
    """Group transcripts that share one genomic event: the same DNA junction or chain, or the same gene pair."""
    events = []  # (keys, members)
    for r in sorted(rows, key=lambda r: (r["dna_bp_A"] is None, r["dna_type"] != "chain", -r["rna_reads"])):
        if r["dna_bp_A"] is not None:
            key = ("junction",) + _junction_key(r)
        elif r["chain"] and r["dna_type"] == "chain":
            key = ("chain", r["chain"])
        else:
            key = None
        hit = next((ev for ev in events if _matches(ev[0], key, r, tol)), None)
        if hit is None:
            hit = (set(), [])
            events.append(hit)
        keys, members = hit
        if key:
            keys.add(key)
        keys.add(("genes", _genes(r)))
        members.append(r)
    out = []
    for i, (_, members) in enumerate(events, 1):
        for r in members:
            r["event"] = f"E{i}"
            r["isoforms"] = len(members)
            out.append(r)
    return out


def add_recurrence(rows_by_sample, tol=5000):
    """Flag DNA-supported events whose junction recurs in other samples (likely germline or reference artefact)."""
    keyed = []
    for s, rows in rows_by_sample.items():
        for r in rows:
            if r["dna_bp_A"] is not None:
                keyed.append((s, r))
    for s, r in keyed:
        k = _junction_key(r)
        others = {s2 for s2, r2 in keyed if s2 != s and _close(_junction_key(r2), k, tol)}
        if others:
            r["flags"] = ",".join(x for x in (r["flags"], f"recurrent_in:{'+'.join(sorted(others))}") if x)
    return rows_by_sample
