from fusorigin.calls import Fusion, merge, same_event


def test_merge_callers():
    a = Fusion("a", "X,Y", "chr1", 100, "chr2", 500, {"r1", "r2", "r3"}, {"pbfusion"})
    b = Fusion("b", "X,Y", "chr2", 520, "chr1", 120, {"r3", "r4"}, {"ctat-LR-fusion"})
    c = Fusion("c", "Z,W", "chr1", 900_000, "chr2", 500, {"r5"}, {"ctat-LR-fusion"})
    assert same_event(a, b)
    m = merge([[a], [b, c]])
    assert len(m) == 2
    assert m[0].callers == {"pbfusion", "ctat-LR-fusion"} and m[0].rc == 4


def test_same_caller_calls_are_not_merged():
    i1 = Fusion("i1", "X,Y", "chr1", 100_000, "chr2", 500_000, {"a", "b", "c"}, {"pbfusion"})
    i2 = Fusion("i2", "X,Y", "chr1", 103_000, "chr2", 500_000, {"d", "e", "f"}, {"pbfusion"})
    rec = Fusion("rec", "Y,X", "chr2", 501_000, "chr1", 101_000, {"g", "h", "i"}, {"pbfusion"})
    assert len(merge([[i1, i2, rec]])) == 3
