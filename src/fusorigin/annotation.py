"""Gene spans from a GTF, used to orient DNA search windows."""
import gzip
from collections import defaultdict


class GeneIndex:
    """Gene spans (first to last exon) per chromosome, read from a GTF or GTF.gz."""

    def __init__(self, gtf, chroms=None):
        genes = defaultdict(lambda: [None, None, None])  # chrom, start, end
        opener = gzip.open if str(gtf).endswith(".gz") else open
        with opener(gtf, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                v = line.split("\t", 9)
                if v[2] != "exon" or (chroms and v[0] not in chroms):
                    continue
                gid = v[8].split('gene_id "', 1)[1].split('"', 1)[0]
                g = genes[gid]
                s, e = int(v[3]) - 1, int(v[4])
                g[0] = v[0]
                g[1] = s if g[1] is None else min(g[1], s)
                g[2] = e if g[2] is None else max(g[2], e)
        self.by_chrom = defaultdict(list)
        for c, s, e in genes.values():
            self.by_chrom[c].append((s, e))

    def genes_at(self, chrom, pos, tol=10):
        """Spans of all genes overlapping pos (with tol bp of slack)."""
        return [(s, e) for s, e in self.by_chrom.get(chrom, ()) if s - tol <= pos <= e + tol]


def search_window(genes, chrom, pos, lost_side, pad=1000, ext=200000, cap=500000, default=150000):
    """Window where the DNA junction must lie: from the RNA breakpoint towards the lost part of the gene.

    lost_side is "right", "left" or None (unknown; symmetric window).
    """
    if lost_side is None:
        return chrom, max(0, pos - default), pos + default
    gs = genes.genes_at(chrom, pos)
    if lost_side == "right":
        end = max(e for _, e in gs) + ext if gs else pos + default
        return chrom, max(0, pos - pad), min(end, pos + cap)
    start = min(s for s, _ in gs) - ext if gs else pos - default
    return chrom, max(0, max(start, pos - cap)), pos + pad
