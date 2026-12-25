from fusorigin.annotation import search_window


class Genes:
    def __init__(self, spans):
        self.spans = spans

    def genes_at(self, chrom, pos, tol=10):
        return [(s, e) for c, s, e in self.spans if c == chrom and s - tol <= pos <= e + tol]


def test_search_window_directions():
    g = Genes([("chr1", 10_000, 60_000)])
    assert search_window(g, "chr1", 20_000, "right") == ("chr1", 19_000, 260_000)
    assert search_window(g, "chr1", 20_000, "left") == ("chr1", 0, 21_000)
    assert search_window(g, "chr1", 20_000, None) == ("chr1", 0, 170_000)
    # capped at 500 kb
    big = Genes([("chr1", 0, 2_000_000)])
    assert search_window(big, "chr1", 1_000_000, "right")[2] == 1_500_000
