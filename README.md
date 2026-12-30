# isoform-profiler

A small CLI tool I built to inspect transcript isoforms, spot alternative splicing events, and calculate PSI.

## What it does

- Converts between 1-based GTF/GFF3 and 0-based half-open coordinates (`coordinates.py`)
- Parses GTF/GFF3 and BED12 files into genes and transcripts (`parsers.py`)
- Finds exon skipping (`SE`), retained introns (`RI`), and alternative 5'/3' splice sites (`A5SS` / `A3SS`) (`splice_graph.py`)
- Computes isoform usage proportions and Percent Spliced In (`PSI`) (`quantify.py`)
- Generates basic exon-intron and isoform usage plots with `matplotlib` (`plots.py`)
- Wraps everything into an `isoform-profiler` command-line tool (`cli.py`)

There is also a small sample file (`data/sample_locus/sample.gtf`) and a few `pytest` tests under `tests/`.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip pytest matplotlib
pip install -e .
```

## Quick examples

Run the tests:

```bash
pytest
```

Inspect a locus (add `--plot locus.png` if you want to save a diagram):

```bash
isoform-profiler inspect data/sample_locus/sample.gtf
```

![Sample locus](locus.png)

Calculate PSI from inclusion and exclusion counts:

```bash
isoform-profiler psi --inc 30 --exc 10
```
