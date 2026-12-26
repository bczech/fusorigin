"""Fusion call parsers (pbfusion, ctat-LR-fusion, generic TSV) and cross-caller merging."""
import re
from dataclasses import dataclass, field

MAIN_CHROM = re.compile(r"(chr)?([0-9]+|X|Y)")


@dataclass
class Fusion:
    """One fusion call: two RNA breakpoints, supporting read names and the callers that reported it."""

    id: str
    genes: str
    chr1: str
    pos1: int
    chr2: str
    pos2: int
    reads: set = field(default_factory=set)
    callers: set = field(default_factory=set)

    @property
    def rc(self):
        """Number of supporting reads."""
        return len(self.reads)


def read_pbfusion(path, min_reads=3, drop_low=True):
    """pbfusion *.breakpoints.groups.bed; keeps FUSION calls on main chromosomes, without LOW confidence by default."""
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in f[10].split(";") if "=" in kv)
            extra = dict(kv.split("=", 1) for kv in f[11].split(";") if "=" in kv)
            if not info.get("CL", "").startswith("FUSION") or (drop_low and f[7] == "LOW"):
                continue
            reads = set(extra.get("RN", "").split(",")) - {""}
            if len(reads) < min_reads or not (MAIN_CHROM.fullmatch(f[0]) and MAIN_CHROM.fullmatch(f[3])):
                continue
            out.append(Fusion(f[6], info.get("GN", "NA"), f[0], int(f[1]), f[3], int(f[4]), reads, {"pbfusion"}))
    return out


def read_ctat(path, min_reads=3):
    """ctat-LR-fusion predictions (final table or the filtered breakpoint_info table)."""
    out = []
    with open(path) as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        missing = {"LeftGene", "LeftBreakpoint", "RightGene", "RightBreakpoint", "LR_accessions"} - set(hdr)
        if missing:
            raise ValueError(f"{path}: not a ctat-LR-fusion table, missing columns {', '.join(sorted(missing))}")
        for i, line in enumerate(fh):
            if not line.strip():
                continue
            d = dict(zip(hdr, line.rstrip("\n").split("\t"), strict=False))
            c1, p1 = d["LeftBreakpoint"].split(":")[:2]
            c2, p2 = d["RightBreakpoint"].split(":")[:2]
            reads = set(d["LR_accessions"].split(",")) - {""}
            if len(reads) < min_reads or not (MAIN_CHROM.fullmatch(c1) and MAIN_CHROM.fullmatch(c2)):
                continue
            genes = d["LeftGene"].split("^")[0] + "," + d["RightGene"].split("^")[0]
            out.append(Fusion(f"CT{i}", genes, c1, int(p1), c2, int(p2), reads, {"ctat-LR-fusion"}))
    return out


def read_generic(path, min_reads=3):
    """TSV with columns id, genes, chr1, pos1, chr2, pos2, reads (comma-separated read names)."""
    out = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(hdr, line.rstrip("\n").split("\t"), strict=False))
            if not line.strip():
                continue
            reads = set(d["reads"].split(",")) - {""}
            if len(reads) >= min_reads and MAIN_CHROM.fullmatch(d["chr1"]) and MAIN_CHROM.fullmatch(d["chr2"]):
                caller = {d.get("caller", "generic")}
                out.append(Fusion(d["id"], d["genes"], d["chr1"], int(d["pos1"]), d["chr2"], int(d["pos2"]), reads, caller))
    return out


READERS = {"pbfusion": read_pbfusion, "ctat": read_ctat, "generic": read_generic}


def same_event(a, b, tol=5000):
    """True if both breakpoints of a and b are within tol bp, in either partner order."""
    for c1, p1, c2, p2 in ((b.chr1, b.pos1, b.chr2, b.pos2), (b.chr2, b.pos2, b.chr1, b.pos1)):
        if a.chr1 == c1 and abs(a.pos1 - p1) <= tol and a.chr2 == c2 and abs(a.pos2 - p2) <= tol:
            return True
    return False


def merge(call_sets, tol=5000):
    """Merge calls from different callers whose breakpoints agree within tol bp (either partner order).

    Calls from the same caller are never merged, so isoforms and reciprocal fusions stay separate rows.
    """
    merged = []
    for calls in call_sets:
        for c in sorted(calls, key=lambda c: -c.rc):
            for m in merged:
                if not (m.callers & c.callers) and same_event(m, c, tol):
                    m.reads |= c.reads
                    m.callers |= c.callers
                    break
            else:
                merged.append(Fusion(c.id, c.genes, c.chr1, c.pos1, c.chr2, c.pos2, set(c.reads), set(c.callers)))
    return merged
