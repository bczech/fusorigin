from fusorigin.calls import Fusion, merge, same_event


def test_merge_callers():
    a = Fusion("a", "X,Y", "chr1", 100, "chr2", 500, {"r1", "r2", "r3"}, {"pbfusion"})
    b = Fusion("b", "X,Y", "chr2", 520, "chr1", 120, {"r3", "r4"}, {"ctat-LR-fusion"})
    c = Fusion("c", "Z,W", "chr1", 900_000, "chr2", 500, {"r5"}, {"ctat-LR-fusion"})
    assert same_event(a, b)
    m = merge([[a], [b, c]])
    assert len(m) == 2
    assert m[0].callers == {"pbfusion", "ctat-LR-fusion"} and m[0].rc == 4
