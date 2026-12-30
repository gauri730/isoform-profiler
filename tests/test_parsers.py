from isoform_profiler.parsers import parse_gtf_gff3


def test_parse_sample_gtf(sample_gtf_path):
    loci = parse_gtf_gff3(sample_gtf_path)
    assert "GENE1" in loci
    locus = loci["GENE1"]
    assert set(locus.transcripts.keys()) == {"TX1", "TX2"}
    assert len(locus.transcripts["TX1"].exons) == 3
    assert len(locus.transcripts["TX2"].exons) == 2
