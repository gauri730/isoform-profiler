# isoform-profiler

Command-line tool I'm building to inspect transcript isoforms, classify alternative splicing events, and check splice usage and PSI.

Right now the project has the basic package layout (`src/isoform_profiler` and `tests`), `pyproject.toml`, and coordinate conversion helpers (`coordinates.py`). Next up are parsers for GTF/GFF3 and BED12 annotations, splice graph event detection, quantification, plots, and CLI commands.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip pytest matplotlib
pip install -e .
