from isoform_profiler.parsers import parse_gtf_gff3
from isoform_profiler.plots import plot_locus_isoforms


def test_plot_locus_isoforms(sample_gtf_path, tmp_path):
    locus = parse_gtf_gff3(sample_gtf_path)["GENE1"]
    out = plot_locus_isoforms(locus, tmp_path / "locus.png")
    assert out.exists()
    assert out.stat().st_size > 0
