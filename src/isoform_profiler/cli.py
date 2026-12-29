from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from isoform_profiler.parsers import parse_bed12, parse_gtf_gff3
from isoform_profiler.plots import plot_locus_isoforms
from isoform_profiler.quantify import compute_psi
from isoform_profiler.splice_graph import classify_splice_events


def _load_loci(annotation_path: Path):
    suffix = annotation_path.suffix.lower()
    if suffix == ".bed12" or suffix == ".bed":
        return parse_bed12(annotation_path)
    return parse_gtf_gff3(annotation_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="isoform-profiler",
        description="Inspect isoforms, classify splice events, and compute PSI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    inspect_p = sub.add_parser("inspect", help="Parse an annotation and list splice events")
    inspect_p.add_argument("annotation", type=Path, help="Path to GTF, GFF3, or BED12 file")
    inspect_p.add_argument("--plot", type=Path, default=None, help="Optional output PNG for locus plot")

    psi_p = sub.add_parser("psi", help="Compute Percent Spliced In (PSI) from inclusion/exclusion counts")
    psi_p.add_argument("--inc", type=float, required=True, help="Inclusion count")
    psi_p.add_argument("--exc", type=float, required=True, help="Exclusion count")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "inspect":
        loci = _load_loci(args.annotation)
        summary = []
        for gene_id, locus in loci.items():
            events = classify_splice_events(locus)
            summary.append(
                {
                    "gene_id": gene_id,
                    "transcripts": len(locus.transcripts),
                    "events": [
                        {
                            "type": ev.event_type,
                            "start": ev.start,
                            "end": ev.end,
                            "inc": list(ev.inclusion_transcripts),
                            "exc": list(ev.exclusion_transcripts),
                        }
                        for ev in events
                    ],
                }
            )
            if args.plot and locus.transcripts:
                plot_locus_isoforms(locus, args.plot)
        print(json.dumps(summary, indent=2))
        return 0

    if args.command == "psi":
        res = compute_psi(args.inc, args.exc)
        print(json.dumps({"inc": res.inclusion_count, "exc": res.exclusion_count, "psi": res.psi}, indent=2))
        return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
