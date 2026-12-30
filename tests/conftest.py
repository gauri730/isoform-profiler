from pathlib import Path
import pytest


@pytest.fixture
def sample_gtf_path() -> Path:
    return Path(__file__).resolve().parent.parent / "data" / "sample_locus" / "sample.gtf"
