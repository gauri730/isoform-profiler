from isoform_profiler.parsers import parse_gtf_gff3


def test_parse_sample_gtf(sample_gtf_path):
    loci = parse_gtf_gff3(sample_gtf_path)
    assert "GENE1" in loci
    locus = loci["GENE1"]
    assert set(locus.transcripts.keys()) == {"TX1", "TX2"}
    assert len(locus.transcripts["TX1"].exons) == 3
    assert len(locus.transcripts["TX2"].exons) == 2


from isoform_profiler.parsers import parse_bed12


def test_parse_bed12_inline(tmp_path):
    bed = tmp_path / "sample.bed12"
    bed.write_text("chr1\t99\t500\tTX1\t0\t+\t99\t500\t0\t3\t51,51,100\t0,150,300\n", encoding="utf-8")
    loci = parse_bed12(bed)
    assert loci
