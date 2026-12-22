from __future__ import annotations

from dataclasses import dataclass

VALID_STRANDS = {"+", "-", "."}


@dataclass(frozen=True)
class GenomicInterval:
    """0-based, half-open genomic interval [start, end)."""

    chrom: str
    start: int
    end: int
    strand: str = "."

    def __post_init__(self) -> None:
        if not self.chrom or not self.chrom.strip():
            raise ValueError("chrom must be a non-empty string")
        if self.strand not in VALID_STRANDS:
            raise ValueError(f"Invalid strand {self.strand!r}; expected one of {sorted(VALID_STRANDS)}")
        if self.start < 0:
            raise ValueError(f"start must be non-negative, got {self.start}")
        if self.end <= self.start:
            raise ValueError(f"end ({self.end}) must be greater than start ({self.start})")

    @property
    def length(self) -> int:
        return self.end - self.start

    def overlaps(self, other: GenomicInterval) -> bool:
        if self.chrom != other.chrom:
            return False
        if self.strand != "." and other.strand != "." and self.strand != other.strand:
            return False
        return self.start < other.end and other.start < self.end


def gtf_to_zero_based(start_1based: int, end_1based: int) -> tuple[int, int]:
    """Convert 1-based closed [start, end] coordinates to 0-based half-open [start, end)."""
    if start_1based < 1:
        raise ValueError(f"1-based start must be at least 1, got {start_1based}")
    if end_1based < start_1based:
        raise ValueError(f"1-based end ({end_1based}) must be greater than or equal to start ({start_1based})")
    return (start_1based - 1, end_1based)


def zero_based_to_gtf(start_0based: int, end_0based: int) -> tuple[int, int]:
    """Convert 0-based half-open [start, end) coordinates to 1-based closed [start, end]."""
    if start_0based < 0:
        raise ValueError(f"0-based start must be non-negative, got {start_0based}")
    if end_0based <= start_0based:
        raise ValueError(f"0-based end ({end_0based}) must be greater than start ({start_0based})")
    return (start_0based + 1, end_0based)
