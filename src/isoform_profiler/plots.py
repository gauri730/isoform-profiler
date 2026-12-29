from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt

from isoform_profiler.parsers import GeneLocus
from isoform_profiler.quantify import IsoformUsage


def plot_locus_isoforms(locus: GeneLocus, out_path: str | Path) -> Path:
    """Draw a multi-track exon-intron diagram for a GeneLocus."""
    tx_list = list(locus.transcripts.values())
    fig, ax = plt.subplots(figsize=(8, max(2.2, 1.1 * len(tx_list) + 0.8)))

    for y_idx, tx in enumerate(tx_list):
        exons = tx.sorted_exons()
        if not exons:
            continue
        min_x = exons[0].start
        max_x = exons[-1].end
        mid_y = y_idx + 0.5
        ax.plot([min_x, max_x], [mid_y, mid_y], color="#888888", linewidth=1.2, zorder=1)
        for ex in exons:
            rect = plt.Rectangle(
                (ex.start, y_idx + 0.25),
                width=ex.length,
                height=0.5,
                facecolor="#2b6cb0",
                edgecolor="#1a365d",
                zorder=2,
            )
            ax.add_patch(rect)

    ax.set_yticks([i + 0.5 for i in range(len(tx_list))])
    ax.set_yticklabels([tx.transcript_id for tx in tx_list])
    ax.set_xlabel(f"Position on {locus.chrom} ({locus.strand})")
    ax.set_title(locus.gene_name or locus.gene_id)
    plt.tight_layout()

    dest = Path(out_path)
    fig.savefig(dest, dpi=150)
    plt.close(fig)
    return dest


def plot_isoform_usage(usages: dict[str, IsoformUsage], out_path: str | Path) -> Path:
    """Plot relative isoform usage proportions."""
    labels = list(usages.keys())
    props = [u.proportion * 100.0 for u in usages.values()]

    fig, ax = plt.subplots(figsize=(6.5, 3.5))
    ax.bar(labels, props, color="#2f855a")
    ax.set_ylabel("Usage (%)")
    ax.set_ylim(0, 100)
    ax.set_title("Isoform Usage Proportions")
    plt.xticks(rotation=20, ha="right")
    plt.tight_layout()

    dest = Path(out_path)
    fig.savefig(dest, dpi=150)
    plt.close(fig)
    return dest
