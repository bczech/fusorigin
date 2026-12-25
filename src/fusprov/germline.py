"""Germline evidence without a matched normal: population SV catalogues and segmental duplications."""
import bisect
import gzip
from collections import defaultdict


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class PopulationSVs:
    """Deletions, insertions (incl. tandem duplications) and inversions from population VCFs (e.g. HGSVC3)."""

    def __init__(self, paths, min_len=50):
        self.svs = defaultdict(list)
        for path in paths:
            for line in _open(path):
                if line[0] == "#":
                    continue
                f = line.rstrip("\n").split("\t")
                info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
                pos = int(f[1])
                t = info.get("SVTYPE")
                if t is None or not f[4].startswith("<"):
                    d = len(f[4]) - len(f[3])
                    t, n = ("INS", d) if d > 0 else ("DEL", -d)
                else:
                    n = abs(int(info.get("SVLEN", 0) or 0)) or int(info.get("END", pos)) - pos
                if n < min_len or t not in ("DEL", "INS", "INV", "DUP"):
                    continue
                if "AF" in info:
                    af = float(info["AF"].split(",")[0])
                else:
                    alleles = [a for g in f[9:] for a in g.split(":")[0].replace("/", "|").split("|") if a != "."]
                    af = sum(a != "0" for a in alleles) / len(alleles) if alleles else 0.0
                end = pos if t == "INS" else pos + n
                self.svs[f[0]].append((pos, end, t, n, af))
        for v in self.svs.values():
            v.sort()
        self.starts = {c: [x[0] for x in v] for c, v in self.svs.items()}

    def match(self, chrom, a, b, max_tol=1000):
        """Population SV explaining an intrachromosomal junction a-b, as 'TYPE:len:AF', or None."""
        lo, hi = min(a, b), max(a, b)
        size = hi - lo
        tol = min(max_tol, max(200, 0.05 * size))
        v, st = self.svs.get(chrom, []), self.starts.get(chrom, [])
        best = None
        i = bisect.bisect_left(st, lo - tol - 1)
        while i < len(v) and v[i][0] <= hi + tol:
            s, e, t, n, af = v[i]
            ok = (t in ("DEL", "INV", "DUP") and abs(s - lo) <= tol and abs(e - hi) <= tol) or \
                 (t == "INS" and (abs(s - lo) <= tol or abs(s - hi) <= tol) and abs(n - size) <= tol)
            if ok and (best is None or af > best[2]):
                best = (t, n, af)
            i += 1
        return None if best is None else f"{best[0]}:{best[1]}:{best[2]:.3f}"


class SegDups:
    """UCSC genomicSuperDups: is a junction joining two copies of one duplication (paralogous, NAHR-like)?"""

    def __init__(self, path, pad=1000):
        self.pad = pad
        self.sd = defaultdict(list)
        for line in _open(path):
            f = line.split("\t")
            self.sd[f[1]].append((int(f[2]), int(f[3]), f[7], int(f[8]), int(f[9])))

    def _hits(self, chrom, pos):
        return [x for x in self.sd.get(chrom, []) if x[0] - self.pad <= pos <= x[1] + self.pad]

    def status(self, chr_a, a, chr_b, b, partner_pad=5000):
        ha = self._hits(chr_a, a)
        if any(oc == chr_b and os - partner_pad <= b <= oe + partner_pad for _, _, oc, os, oe in ha):
            return "paralog_pair"
        return "segdup" if ha or self._hits(chr_b, b) else None
