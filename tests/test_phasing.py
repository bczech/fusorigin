import pytest

from fusorigin.phasing import call, majority


def test_call_and_majority():
    assert call({(7, 1): 4, (7, 2): 1}) == (7, 1, 5)
    assert call({(7, 1): 2, (7, 2): 2}) is None
    assert majority([(7, 1, 3), (7, 1, 2), (7, 2, 1), None]) == (7, 1, 3, pytest.approx(2 / 3))
