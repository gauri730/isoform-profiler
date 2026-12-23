from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
import urllib.parse

from isoform_profiler.coordinates import GenomicInterval, gtf_to_zero_based


@dataclass
class Transcript:
    transcript_id: str
    gene_id: str
    chrom: str
    strand: str
    exons: list[GenomicInterval] = field(default_factory=list)
    gene_name: str | None = None

    def sorted_exons(self) -> list[GenomicInterval]:
        return sorted(self.exons, key=lambda ex: (ex.start, ex.end))

    def introns(self) -> list[GenomicInterval]:
        exons = self.sorted_exons()
        result: list[GenomicInterval] = []
        for left, right in zip(exons, exons[1:]):
            if right.start > left.end:
                result.append(
                    GenomicInterval(
                        chrom=self.chrom,
                        start=left.end,
                        end=right.start,
                        strand=self.strand,
                    )
                )
        return result


@dataclass
class GeneLocus:
    gene_id: str
    chrom: str
    strand: str
    transcripts: dict[str, Transcript] = field(default_factory=dict)
    gene_name: str | None = None


def _parse_gtf_attributes(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for part in attr_field.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if " " in part:
            key, val = part.split(None, 1)
            attrs[key.strip()] = val.strip().strip('"')
    return attrs


def _parse_gff3_attributes(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_field.strip().split(";"):
        if "=" not in item:
            continue
        key, val = item.split("=", 1)
        attrs[urllib.parse.unquote(key.strip())] = urllib.parse.unquote(val.strip())
    return attrs


def parse_gtf_gff3(path: str | Path) -> dict[str, GeneLocus]:
    """Parse exon features from a GTF or GFF3 file into GeneLocus objects."""
    loci: dict[str, GeneLocus] = {}
    transcript_meta: dict[str, tuple[str, str, str, str, str | None]] = {}
    transcript_exons: dict[str, list[GenomicInterval]] = defaultdict(list)

    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue
            chrom, _source, feature, start_s, end_s, _score, strand, _frame, attr_s = cols[:9]
            if feature != "exon":
                continue

            start_0, end_0 = gtf_to_zero_based(int(start_s), int(end_s))
            interval = GenomicInterval(chrom=chrom, start=start_0, end=end_0, strand=strand)

            is_gff3 = "=" in attr_s and '"' not in attr_s
            attrs = _parse_gff3_attributes(attr_s) if is_gff3 else _parse_gtf_attributes(attr_s)

            tx_id = attrs.get("transcript_id") or attrs.get("Parent") or attrs.get("ID")
            gene_id = attrs.get("gene_id") or attrs.get("gene") or tx_id
            gene_name = attrs.get("gene_name") or attrs.get("Name")
            if not tx_id or not gene_id:
                continue

            transcript_meta[tx_id] = (gene_id, chrom, strand, tx_id, gene_name)
            transcript_exons[tx_id].append(interval)

    for tx_id, (gene_id, chrom, strand, _, gene_name) in transcript_meta.items():
        locus = loci.setdefault(
            gene_id,
            GeneLocus(gene_id=gene_id, chrom=chrom, strand=strand, gene_name=gene_name),
        )
        if gene_name and not locus.gene_name:
            locus.gene_name = gene_name
        locus.transcripts[tx_id] = Transcript(
            transcript_id=tx_id,
            gene_id=gene_id,
            chrom=chrom,
            strand=strand,
            exons=transcript_exons[tx_id],
            gene_name=gene_name,
        )

    return loci


def parse_bed12(path: str | Path) -> dict[str, GeneLocus]:
    """Parse BED12 records into GeneLocus objects using 0-based half-open block coordinates."""
    loci: dict[str, GeneLocus] = {}

    with Path(path).open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 12:
                continue

            chrom = cols[0]
            chrom_start = int(cols[1])
            tx_id = cols[3]
            strand = cols[5] if cols[5] in {"+", "-", "."} else "."
            block_count = int(cols[9])
            block_sizes = [int(x) for x in cols[10].rstrip(",").split(",") if x]
            block_starts = [int(x) for x in cols[11].rstrip(",").split(",") if x]

            if len(block_sizes) != block_count or len(block_starts) != block_count:
                raise ValueError(f"Malformed BED12 block arrays for transcript {tx_id}")

            gene_id = tx_id.split("_iso")[0].split(".")[0]
            exons = [
                GenomicInterval(
                    chrom=chrom,
                    start=chrom_start + offset,
                    end=chrom_start + offset + size,
                    strand=strand,
                )
                for offset, size in zip(block_starts, block_sizes)
            ]

            locus = loci.setdefault(gene_id, GeneLocus(gene_id=gene_id, chrom=chrom, strand=strand))
            locus.transcripts[tx_id] = Transcript(
                transcript_id=tx_id,
                gene_id=gene_id,
                chrom=chrom,
                strand=strand,
                exons=exons,
            )

    return loci
