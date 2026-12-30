from isoform_profiler.parsers import parse_gtf_gff3
from isoform_profiler.splice_graph import classify_splice_events


def test_detects_exon_skipping(sample_gtf_path):
    locus = parse_gtf_gff3(sample_gtf_path)["GENE1"]
    events = classify_splice_events(locus)
    se_events = [e for e in events if e.event_type == "SE"]
    assert len(se_events) == 1
    assert se_events[0].start == 249
    assert se_events[0].end == 300
    assert se_events[0].inclusion_transcripts == ("TX1",)
    assert se_events[0].exclusion_transcripts == ("TX2",)
