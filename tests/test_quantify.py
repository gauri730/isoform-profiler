from isoform_profiler.quantify import compute_isoform_usage, compute_psi


def test_psi_and_usage():
    psi = compute_psi(30, 10)
    assert psi.psi == 75.0
    usage = compute_isoform_usage({"TX1": 75.0, "TX2": 25.0})
    assert usage["TX1"].proportion == 0.75
