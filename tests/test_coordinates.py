import pytest
from isoform_profiler.coordinates import GenomicInterval, gtf_to_zero_based, zero_based_to_gtf


def test_gtf_zero_based_roundtrip():
    s0, e0 = gtf_to_zero_based(100, 150)
    assert (s0, e0) == (99, 150)
    assert zero_based_to_gtf(s0, e0) == (100, 150)


def test_interval_validation():
    iv = GenomicInterval("chr1", 0, 50, "+")
    assert iv.length == 50
    with pytest.raises(ValueError):
        GenomicInterval("chr1", 50, 50, "+")
