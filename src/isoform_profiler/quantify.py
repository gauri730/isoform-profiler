from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class IsoformUsage:
    transcript_id: str
    count: float
    proportion: float


@dataclass(frozen=True)
class PsiSummary:
    inclusion_count: float
    exclusion_count: float
    psi: float | None  # Range [0.0, 100.0]


@dataclass(frozen=True)
class DifferentialShift:
    feature_id: str
    cond_a_value: float | None
    cond_b_value: float | None
    delta: float | None


def compute_isoform_usage(counts: dict[str, float]) -> dict[str, IsoformUsage]:
    """Compute relative isoform proportion within a locus."""
    total = sum(max(0.0, v) for v in counts.values())
    if total == 0.0:
        return {
            tx_id: IsoformUsage(transcript_id=tx_id, count=max(0.0, v), proportion=0.0)
            for tx_id, v in counts.items()
        }
    return {
        tx_id: IsoformUsage(
            transcript_id=tx_id,
            count=max(0.0, v),
            proportion=max(0.0, v) / total,
        )
        for tx_id, v in counts.items()
    }


def compute_psi(inclusion_count: float, exclusion_count: float) -> PsiSummary:
    """Compute Percent Spliced In (PSI) = 100 * inc / (inc + exc)."""
    inc = max(0.0, inclusion_count)
    exc = max(0.0, exclusion_count)
    denom = inc + exc
    psi = None if denom == 0.0 else (100.0 * inc / denom)
    return PsiSummary(inclusion_count=inc, exclusion_count=exc, psi=psi)


def compare_conditions(
    cond_a: dict[str, float],
    cond_b: dict[str, float],
) -> list[DifferentialShift]:
    """Compute differences (cond_b - cond_a) across shared or union feature keys."""
    keys = sorted(set(cond_a) | set(cond_b))
    shifts: list[DifferentialShift] = []
    for k in keys:
        a_val = cond_a.get(k)
        b_val = cond_b.get(k)
        delta = None if (a_val is None or b_val is None) else (b_val - a_val)
        shifts.append(
            DifferentialShift(
                feature_id=k,
                cond_a_value=a_val,
                cond_b_value=b_val,
                delta=delta,
            )
        )
    return shifts
