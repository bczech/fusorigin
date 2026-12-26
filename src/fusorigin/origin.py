"""Per-fusion origin: DNA junction in tumour (and normal), event type, haplotype, classification."""
import statistics
from collections import Counter

from .annotation import search_window
from .junctions import find_junctions, junction_type
from .phasing import call, majority, concordance

RNA_WIN = 150000

COLUMNS = ["event", "isoforms", "id", "callers", "genes", "rna_reads", "chr_A", "pos_A", "chr_B", "pos_B", "window_A", "window_B",
           "dna_type", "dna_reads", "dna_bp_A", "dna_bp_B", "dna_dist_A", "dna_dist_B", "insert_bp", "chain", "chain_reads",
           "normal_reads", "population_sv", "segdup", "origin",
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


def evaluate(f, rna_alns, tumour, normal, genes, snps, min_reads=3, pop=None, segdups=None):
    """One output row (dict keyed by COLUMNS, without event and isoforms) for fusion f."""
    rA, rB, lost = rna_evidence(f, rna_alns, snps)
    wa = search_window(genes, f.chr1, f.pos1, lost[0])
    wb = search_window(genes, f.chr2, f.pos2, lost[1])
    t = find_junctions(tumour, wa, wb)
    jtype = junction_type(t, min_reads)
    pairs = t["pairs"] if jtype in ("direct", "insertion", "deletion") else t["chain_pairs"] if jtype == "chain" else []
    dA = majority([call(snps.votes(a)) for a, _ in pairs])
    dB = majority([call(snps.votes(b)) for _, b in pairs])
    bridging = sum(1 for a, b in pairs if call(snps.votes(a)) and call(snps.votes(b)))
    dna_reads = t["reads"] if jtype != "chain" else t["chain_reads"]
    n_reads, origin = None, None
    if normal is not None and jtype != "none":
        n = find_junctions(normal, wa, wb)
        n_reads = max(n["reads"], n["chain_reads"])
        origin = "somatic" if n_reads == 0 else "germline" if n_reads >= 2 else "ambiguous"
    pop_sv = sd = None
    if jtype != "none" and t["bp_a"] is not None:
        if pop is not None and f.chr1 == f.chr2:
            pop_sv = pop.match(f.chr1, t["bp_a"], t["bp_b"])
        if segdups is not None:
            sd = segdups.status(f.chr1, t["bp_a"], f.chr2, t["bp_b"])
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
    if jtype == "none" and f.chr1 == f.chr2 and abs(f.pos1 - f.pos2) < 300000:
        flags.append("readthrough_candidate")
    if 0 < t["reads"] < min_reads or 0 < t["chain_reads"] < min_reads:
        flags.append("weak_dna")
    row = {"id": f.id, "callers": ",".join(sorted(f.callers)), "genes": f.genes, "rna_reads": f.rc,
           "chr_A": f.chr1, "pos_A": f.pos1, "chr_B": f.chr2, "pos_B": f.pos2,
           "window_A": f"{wa[0]}:{wa[1]}-{wa[2]}", "window_B": f"{wb[0]}:{wb[1]}-{wb[2]}",
           "dna_type": jtype, "dna_reads": dna_reads, "dna_bp_A": t["bp_a"], "dna_bp_B": t["bp_b"],
           "dna_dist_A": None if t["bp_a"] is None else abs(t["bp_a"] - f.pos1),
           "dna_dist_B": None if t["bp_b"] is None else abs(t["bp_b"] - f.pos2),
           "insert_bp": t["insert"], "chain": t["chain"], "chain_reads": t["chain_reads"],
           "normal_reads": n_reads, "population_sv": pop_sv, "segdup": sd, "origin": origin,
           "rna_hap_A": _hap(rA), "rna_hap_B": _hap(rB), "dna_hap_A": _hap(dA), "dna_hap_B": _hap(dB),
           "dna_bridging_reads": bridging, "hap_concordance_A": concordance(rA, dA), "hap_concordance_B": concordance(rB, dB),
           "het_snps_A": snps.count_near(f.chr1, f.pos1, RNA_WIN), "het_snps_B": snps.count_near(f.chr2, f.pos2, RNA_WIN),
           "class": cls, "flags": ",".join(flags) or None}
    return row


def group_events(rows, tol=100):
    """Group transcript isoforms that share one genomic event (same DNA junction or chain; otherwise same gene pair)."""
    events = []  # (key, members)
    for r in sorted(rows, key=lambda r: -r["rna_reads"]):
        if r["dna_bp_A"] is not None:
            key = ("junction", r["chr_A"], r["dna_bp_A"], r["chr_B"], r["dna_bp_B"])
        elif r["chain"] and r["dna_type"] == "chain":
            key = ("chain", r["chain"])
        else:
            key = ("genes", frozenset(g for g in r["genes"].split(",") if g not in ("N/A", "NA")))
        for k, members in events:
            if k[0] == key[0] == "junction":
                if (k[1], k[3]) == (key[1], key[3]) and abs(k[2] - key[2]) <= tol and abs(k[4] - key[4]) <= tol:
                    members.append(r)
                    break
            elif k == key:
                members.append(r)
                break
        else:
            events.append((key, [r]))
    for i, (_, members) in enumerate(events, 1):
        for r in members:
            r["event"] = f"E{i}"
            r["isoforms"] = len(members)
    return [r for _, members in events for r in members]


def add_recurrence(rows_by_sample, tol=5000):
    """Flag DNA-supported events whose junction recurs in other samples (likely germline or reference artefact)."""
    keyed = []
    for s, rows in rows_by_sample.items():
        for r in rows:
            if r["dna_bp_A"] is not None:
                keyed.append((s, r))
    for s, r in keyed:
        others = {s2 for s2, r2 in keyed if s2 != s and r2["chr_A"] == r["chr_A"] and r2["chr_B"] == r["chr_B"]
                  and abs(r2["dna_bp_A"] - r["dna_bp_A"]) <= tol and abs(r2["dna_bp_B"] - r["dna_bp_B"]) <= tol}
        if others:
            r["flags"] = ",".join(x for x in (r["flags"], f"recurrent_in:{'+'.join(sorted(others))}") if x)
    return rows_by_sample
