"""Visualization utilities for AutoBioPipe."""

from __future__ import annotations

from dataclasses import dataclass
import os
from pathlib import Path
import tempfile
from typing import Sequence

from autobiopipe.config import VisualizationConfig
from autobiopipe.parser import AnyRecord
from autobiopipe.qc import QCResult


@dataclass
class VisualizationArtifacts:
    """Paths to generated visualization files."""

    gc_distribution: Path
    length_distribution: Path
    quality_profile: Path


def _load_pyplot() -> object:
    """Import matplotlib.pyplot with a non-interactive backend."""
    os.environ.setdefault(
        "MPLCONFIGDIR",
        str(Path(tempfile.gettempdir()) / "autobiopipe-mpl-cache"),
    )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _apply_style(plt: object, config: VisualizationConfig) -> None:
    """Apply a clean scientific plotting style."""
    plt.style.use("default")
    plt.rcParams.update(
        {
            "figure.dpi": config.dpi,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def _save_gc_distribution(
    records: Sequence[AnyRecord],
    qc_result: QCResult,
    output_path: Path,
    config: VisualizationConfig,
) -> Path:
    """Save the GC-distribution histogram using streaming bins when available."""
    plt = _load_pyplot()
    _apply_style(plt, config)
    figure, axis = plt.subplots(figsize=(6.5, 4.0))
    if qc_result.gc_fine_histogram:
        bins = sorted(qc_result.gc_fine_histogram.keys())
        weights = [qc_result.gc_fine_histogram[b] for b in bins]
        axis.hist(
            bins,
            weights=weights,
            bins=min(config.histogram_bins, max(5, len(bins))),
            color="#2A6F97",
        )
    else:
        values = [record.gc_content() for record in records]
        axis.hist(values, bins=min(config.histogram_bins, max(5, len(values))), color="#2A6F97")
    axis.set_title("GC Distribution")
    axis.set_xlabel("GC content (%)")
    axis.set_ylabel("Sequence count")
    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)
    return output_path


def _save_length_distribution(
    records: Sequence[AnyRecord],
    qc_result: QCResult,
    output_path: Path,
    config: VisualizationConfig,
) -> Path:
    """Save the sequence-length histogram using streaming counts when available."""
    plt = _load_pyplot()
    _apply_style(plt, config)
    figure, axis = plt.subplots(figsize=(6.5, 4.0))
    if qc_result.length_counts:
        lengths = sorted(qc_result.length_counts.keys())
        weights = [qc_result.length_counts[length] for length in lengths]
        axis.hist(
            lengths,
            weights=weights,
            bins=min(config.histogram_bins, max(5, len(lengths))),
            color="#468FAF",
        )
    else:
        values = [len(record) for record in records]
        axis.hist(values, bins=min(config.histogram_bins, max(5, len(values))), color="#468FAF")
    axis.set_title("Length Distribution")
    axis.set_xlabel("Length (bp)")
    axis.set_ylabel("Sequence count")
    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)
    return output_path


def _save_quality_profile(
    qc_result: QCResult,
    output_path: Path,
    config: VisualizationConfig,
) -> Path:
    """Save the quality profile plot or a FASTA placeholder."""
    plt = _load_pyplot()
    _apply_style(plt, config)
    figure, axis = plt.subplots(figsize=(6.5, 4.0))
    if qc_result.quality is not None and qc_result.quality.per_position_means:
        positions = list(range(1, len(qc_result.quality.per_position_means) + 1))
        axis.plot(positions, qc_result.quality.per_position_means, color="#01497C", linewidth=2.0)
        axis.set_title(f"Per-base Quality Profile ({qc_result.quality.phred_encoding})")
        axis.set_xlabel("Base position")
        axis.set_ylabel("Mean Phred score")
    else:
        axis.text(
            0.5,
            0.5,
            "Quality profile not available for FASTA input",
            ha="center",
            va="center",
            fontsize=11,
            transform=axis.transAxes,
        )
        axis.set_title("Per-base Quality Profile")
        axis.set_xticks([])
        axis.set_yticks([])
    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)
    return output_path


def generate_visualizations(
    records: Sequence[AnyRecord],
    qc_result: QCResult,
    output_dir: Path,
    config: VisualizationConfig,
) -> VisualizationArtifacts:
    """Generate AutoBioPipe figures from streaming histograms and quality profiles."""
    output_dir.mkdir(parents=True, exist_ok=True)
    gc_path = _save_gc_distribution(records, qc_result, output_dir / "gc_distribution.png", config)
    length_path = _save_length_distribution(
        records,
        qc_result,
        output_dir / "length_distribution.png",
        config,
    )
    quality_path = _save_quality_profile(
        qc_result,
        output_dir / "quality_profile.png",
        config,
    )
    return VisualizationArtifacts(
        gc_distribution=gc_path,
        length_distribution=length_path,
        quality_profile=quality_path,
    )
