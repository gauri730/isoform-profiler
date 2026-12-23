from __future__ import annotations

from dataclasses import dataclass

from isoform_profiler.coordinates import GenomicInterval
from isoform_profiler.parsers import GeneLocus


@dataclass(frozen=True)
class SpliceEvent:
    event_type: str  # "SE", "RI", "A5SS", "A3SS"
    chrom: str
    strand: str
    start: int
    end: int
    inclusion_transcripts: tuple[str, ...]
    exclusion_transcripts: tuple[str, ...]
    description: str


def classify_splice_events(locus: GeneLocus) -> list[SpliceEvent]:
    """Identify core alternative splicing events across transcripts in a locus."""
    events: list[SpliceEvent] = []
    tx_items = list(locus.transcripts.items())
    if len(tx_items) < 2:
        return events

    tx_exons = {tx_id: tx.sorted_exons() for tx_id, tx in tx_items}
    tx_introns = {tx_id: set(tx.introns()) for tx_id, tx in tx_items}

    # 1. Exon skipping (SE): exon E present in some isoforms, while a spanning intron bridges E
    all_exons: dict[GenomicInterval, set[str]] = {}
    for tx_id, exons in tx_exons.items():
        for ex in exons:
            all_exons.setdefault(ex, set()).add(tx_id)

    for exon, inc_set in sorted(all_exons.items(), key=lambda item: (item[0].start, item[0].end)):
        exc_set = set()
        for tx_id, introns in tx_introns.items():
            if tx_id in inc_set:
                continue
            if any(intr.start <= exon.start and intr.end >= exon.end for intr in introns):
                exc_set.add(tx_id)
        if inc_set and exc_set:
            events.append(
                SpliceEvent(
                    event_type="SE",
                    chrom=locus.chrom,
                    strand=locus.strand,
                    start=exon.start,
                    end=exon.end,
                    inclusion_transcripts=tuple(sorted(inc_set)),
                    exclusion_transcripts=tuple(sorted(exc_set)),
                    description=f"Skipped exon {exon.start}-{exon.end}",
                )
            )

    # 2. Retained intron (RI): intron I spliced in some isoforms, covered by an exon in others
    all_introns: dict[GenomicInterval, set[str]] = {}
    for tx_id, introns in tx_introns.items():
        for intr in introns:
            all_introns.setdefault(intr, set()).add(tx_id)

    for intr, spliced_set in sorted(all_introns.items(), key=lambda item: (item[0].start, item[0].end)):
        retained_set = set()
        for tx_id, exons in tx_exons.items():
            if tx_id in spliced_set:
                continue
            if any(ex.start <= intr.start and ex.end >= intr.end for ex in exons):
                retained_set.add(tx_id)
        if spliced_set and retained_set:
            events.append(
                SpliceEvent(
                    event_type="RI",
                    chrom=locus.chrom,
                    strand=locus.strand,
                    start=intr.start,
                    end=intr.end,
                    inclusion_transcripts=tuple(sorted(retained_set)),
                    exclusion_transcripts=tuple(sorted(spliced_set)),
                    description=f"Retained intron {intr.start}-{intr.end}",
                )
            )

    # 3. Alternative donor/acceptor splice sites sharing one boundary
    intron_list = sorted(all_introns.keys(), key=lambda x: (x.start, x.end))
    for i, left in enumerate(intron_list):
        for right in intron_list[i + 1 :]:
            if left.start == right.start and left.end != right.end:
                ev_type = "A3SS" if locus.strand in {"+", "."} else "A5SS"
                events.append(
                    SpliceEvent(
                        event_type=ev_type,
                        chrom=locus.chrom,
                        strand=locus.strand,
                        start=min(left.end, right.end),
                        end=max(left.end, right.end),
                        inclusion_transcripts=tuple(sorted(all_introns[right])),
                        exclusion_transcripts=tuple(sorted(all_introns[left])),
                        description=f"{ev_type} alternative end {left.end} vs {right.end}",
                    )
                )
            elif left.end == right.end and left.start != right.start:
                ev_type = "A5SS" if locus.strand in {"+", "."} else "A3SS"
                events.append(
                    SpliceEvent(
                        event_type=ev_type,
                        chrom=locus.chrom,
                        strand=locus.strand,
                        start=min(left.start, right.start),
                        end=max(left.start, right.start),
                        inclusion_transcripts=tuple(sorted(all_introns[left])),
                        exclusion_transcripts=tuple(sorted(all_introns[right])),
                        description=f"{ev_type} alternative start {left.start} vs {right.start}",
                    )
                )

    return events
