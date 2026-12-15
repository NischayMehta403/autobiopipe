"""Cohort-level outlier detection, lane/flowcell batch effects, and QC drift tracking."""

from __future__ import annotations

import csv
import json
import math
import statistics
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from autobiopipe._version import __version__
from autobiopipe.assays import resolve_assay_profile
from autobiopipe.biology import analyze_biology
from autobiopipe.config import AutoBioPipeConfig, load_config
from autobiopipe.contamination import screen_contamination
from autobiopipe.decision import DecisionEngine
from autobiopipe.detect import detect_file
from autobiopipe.forensics import analyze_forensics
from autobiopipe.parser import parse_file
from autobiopipe.qc import run_qc_streaming
from autobiopipe.remediation import generate_fix_commands

_METRIC_FLOORS: dict[str, float] = {
    "mean_quality": 1.0,
    "gc_mean": 1.5,
    "gc_std": 1.0,
    "length_mean": 2.0,
    "length_cv": 0.02,
    "n_fraction": 0.005,
    "duplicate_fraction": 0.03,
    "adapter_fraction": 0.015,
    "poly_g_fraction": 0.015,
    "mycoplasma_fraction": 0.002,
    "phix174_fraction": 0.01,
    "human_rrna_fraction": 0.02,
}

_BATCH_MIN_DELTA: dict[str, float] = {
    "mean_quality": 3.0,
    "poly_g_fraction": 0.04,
    "adapter_fraction": 0.04,
    "gc_mean": 4.0,
    "duplicate_fraction": 0.12,
}

_DRIFT_MIN_SPAN: dict[str, float] = {
    "mean_quality": 2.5,
    "poly_g_fraction": 0.03,
    "adapter_fraction": 0.03,
    "n_fraction": 0.01,
    "duplicate_fraction": 0.10,
}


@dataclass
class MetricOutlier:
    """One metric where a sample deviates significantly from the cohort."""

    metric: str
    value: float
    cohort_median: float
    robust_z: float
    direction: str  # high | low


@dataclass
class SampleCohortEntry:
    """Per-sample feature vector, metadata, and outlier scores."""

    sample_name: str
    file_path: str
    overall_status: str
    inferred_assay: str
    assay_used: str
    flowcell_id: str
    lane: Optional[int]
    run_number: Optional[int]
    metrics: dict[str, float] = field(default_factory=dict)
    z_scores: dict[str, float] = field(default_factory=dict)
    is_outlier: bool = False
    outlier_score: float = 0.0
    flagged_metrics: list[MetricOutlier] = field(default_factory=list)


@dataclass
class BatchEffectAlert:
    """Detected systematic difference across flowcells or lanes."""

    group_by: str
    metric: str
    group_medians: dict[str, float]
    max_delta: float
    message: str


@dataclass
class DriftAlert:
    """Detected monotonic QC drift across sequential runs/samples."""

    metric: str
    spearman_rho: float
    span: float
    direction: str
    message: str


@dataclass
class CohortReport:
    """Complete cohort-level QC analysis result."""

    schema_version: str
    autobiopipe_version: str
    sample_count: int
    z_threshold: float
    samples: list[SampleCohortEntry] = field(default_factory=list)
    outlier_samples: list[str] = field(default_factory=list)
    cohort_medians: dict[str, float] = field(default_factory=dict)
    batch_effects: list[BatchEffectAlert] = field(default_factory=list)
    drift_alerts: list[DriftAlert] = field(default_factory=list)
    summary: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "autobiopipe_version": self.autobiopipe_version,
            "sample_count": self.sample_count,
            "z_threshold": self.z_threshold,
            "summary": self.summary,
            "outlier_samples": list(self.outlier_samples),
            "cohort_medians": dict(self.cohort_medians),
            "batch_effects": [
                {
                    "group_by": b.group_by,
                    "metric": b.metric,
                    "group_medians": b.group_medians,
                    "max_delta": round(b.max_delta, 4),
                    "message": b.message,
                }
                for b in self.batch_effects
            ],
            "drift_alerts": [
                {
                    "metric": d.metric,
                    "spearman_rho": round(d.spearman_rho, 4),
                    "span": round(d.span, 4),
                    "direction": d.direction,
                    "message": d.message,
                }
                for d in self.drift_alerts
            ],
            "samples": [
                {
                    "sample_name": s.sample_name,
                    "file_path": s.file_path,
                    "overall_status": s.overall_status,
                    "inferred_assay": s.inferred_assay,
                    "assay_used": s.assay_used,
                    "flowcell_id": s.flowcell_id,
                    "lane": s.lane,
                    "run_number": s.run_number,
                    "is_outlier": s.is_outlier,
                    "outlier_score": round(s.outlier_score, 3),
                    "metrics": {k: round(v, 6) for k, v in s.metrics.items()},
                    "z_scores": {k: round(v, 3) for k, v in s.z_scores.items()},
                    "flagged_metrics": [
                        {
                            "metric": m.metric,
                            "value": round(m.value, 6),
                            "cohort_median": round(m.cohort_median, 6),
                            "robust_z": round(m.robust_z, 3),
                            "direction": m.direction,
                        }
                        for m in s.flagged_metrics
                    ],
                }
                for s in self.samples
            ],
        }


def _extract_entry_from_json(path: Path) -> SampleCohortEntry:
    """Load sample metrics from a saved AutoBioPipe JSON report."""
    with path.open("r", encoding="utf-8") as handle:
        payload: Mapping[str, Any] = json.load(handle)

    qc = payload["qc"]
    decision = payload["decision"]
    detection = payload["detection"]
    forensics = qc.get("forensics") or {}
    headers = forensics.get("headers") or {}
    screening = qc.get("screening") or {}
    contamination = qc.get("contamination") or {}

    metrics: dict[str, float] = {
        "gc_mean": float(qc["gc"]["mean"]),
        "gc_std": float(qc["gc"]["std_dev"]),
        "length_mean": float(qc["length"]["mean"]),
        "length_cv": float(qc["length"]["coefficient_of_variation"]),
        "n_fraction": float(qc["n_fraction"]),
        "duplicate_fraction": float(qc.get("duplicate_fraction", 0.0)),
        "adapter_fraction": float(screening.get("adapter_fraction", 0.0)),
        "poly_g_fraction": float(screening.get("poly_g_fraction", 0.0)),
    }
    if qc.get("quality") is not None:
        metrics["mean_quality"] = float(qc["quality"]["mean_per_read"])

    for target in contamination.get("targets", []):
        key = str(target["target"])
        if key in {"mycoplasma", "phix174", "human_rrna"}:
            metrics[f"{key}_fraction"] = float(target["matched_fraction"])

    flowcells = headers.get("flowcell_ids") or []
    lanes = headers.get("lanes") or []
    runs = headers.get("run_numbers") or []

    return SampleCohortEntry(
        sample_name=str(qc.get("file_name", path.stem)),
        file_path=str(detection.get("file_path", path)),
        overall_status=str(decision.get("overall_status", "UNKNOWN")),
        inferred_assay=str(forensics.get("inferred_assay", "unknown")),
        assay_used=str(qc.get("assay_used", "generic")),
        flowcell_id=str(flowcells[0]) if flowcells else "unknown",
        lane=int(lanes[0]) if lanes else None,
        run_number=int(runs[0]) if runs else None,
        metrics=metrics,
    )


def _extract_entry_from_sequence(
    path: Path,
    config: AutoBioPipeConfig,
) -> SampleCohortEntry:
    """Run lightweight streaming QC + forensics + contamination on one sequence file."""
    resolved = Path(path).expanduser().resolve()
    detection = detect_file(resolved)
    if detection.file_type == "unknown":
        raise ValueError(f"Unable to determine file type for '{resolved.name}'")

    stream = parse_file(
        resolved,
        detection.file_type,
        max_records=config.pipeline.max_records,
    )
    bundle = run_qc_streaming(
        stream,
        file_name=resolved.name,
        file_type=detection.file_type,
        quality_threshold=config.qc.min_avg_quality,
        reservoir_size=config.pipeline.reservoir_size,
    )
    qc = bundle.qc_result
    qc.forensics = analyze_forensics(bundle)
    assay = resolve_assay_profile(
        config.pipeline.assay,
        inferred_assay=qc.forensics.inferred_assay if qc.forensics else None,
    )
    qc.assay_used = assay.name
    qc.biology = analyze_biology(
        bundle.reservoir,
        config.biology,
        file_type=detection.file_type,
        duplicate_fraction_override=qc.duplicate_fraction,
    )
    qc.sequence_scale = qc.biology.sequence_scale
    qc.contamination = screen_contamination(bundle.reservoir)
    fix_commands = generate_fix_commands(detection, qc, assay)
    decision = DecisionEngine(config).evaluate(qc, fix_commands=fix_commands)

    metrics: dict[str, float] = {
        "gc_mean": qc.gc.mean,
        "gc_std": qc.gc.std_dev,
        "length_mean": qc.length.mean,
        "length_cv": qc.length.coefficient_of_variation,
        "n_fraction": qc.n_fraction,
        "duplicate_fraction": qc.duplicate_fraction,
        "adapter_fraction": qc.screening.adapter_fraction if qc.screening else 0.0,
        "poly_g_fraction": qc.screening.poly_g_fraction if qc.screening else 0.0,
    }
    if qc.quality is not None:
        metrics["mean_quality"] = qc.quality.mean_per_read
    if qc.contamination is not None:
        for hit in qc.contamination.targets:
            if hit.target in {"mycoplasma", "phix174", "human_rrna"}:
                metrics[f"{hit.target}_fraction"] = hit.matched_fraction

    hdr = qc.forensics.headers if qc.forensics else None
    return SampleCohortEntry(
        sample_name=resolved.name,
        file_path=str(resolved),
        overall_status=decision.overall_status,
        inferred_assay=qc.forensics.inferred_assay if qc.forensics else "unknown",
        assay_used=assay.name,
        flowcell_id=hdr.flowcell_ids[0] if (hdr and hdr.flowcell_ids) else "unknown",
        lane=hdr.lanes[0] if (hdr and hdr.lanes) else None,
        run_number=hdr.run_numbers[0] if (hdr and hdr.run_numbers) else None,
        metrics=metrics,
    )


def compute_robust_z_scores(values: Sequence[float], metric_name: str = "") -> tuple[float, list[float]]:
    """Compute modified z-scores using median and MAD with safe zero-MAD fallback."""
    if not values:
        return 0.0, []
    med = statistics.median(values)
    if len(values) < 3:
        return med, [0.0 for _ in values]

    abs_devs = [abs(v - med) for v in values]
    mad = statistics.median(abs_devs)
    floor = _METRIC_FLOORS.get(metric_name, 1e-4)

    if mad > 1e-12:
        scale = max(mad / 0.6745, floor)
    else:
        mean_ad = sum(abs_devs) / len(abs_devs)
        scale = max(mean_ad * 1.253314, floor)

    z_scores = [(v - med) / scale for v in values]
    return med, z_scores


def _spearman_rho(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Compute Spearman rank correlation with average-rank tie handling."""
    n = len(xs)
    if n < 3:
        return 0.0

    def _ranks(vals: Sequence[float]) -> list[float]:
        indexed = sorted(enumerate(vals), key=lambda kv: kv[1])
        ranks = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
                j += 1
            avg_rank = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                ranks[indexed[k][0]] = avg_rank
            i = j + 1
        return ranks

    rx = _ranks(xs)
    ry = _ranks(ys)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den_x = math.sqrt(sum((a - mx) ** 2 for a in rx))
    den_y = math.sqrt(sum((b - my) ** 2 for b in ry))
    if den_x == 0 or den_y == 0:
        return 0.0
    return num / (den_x * den_y)


def _detect_batch_effects(samples: Sequence[SampleCohortEntry]) -> list[BatchEffectAlert]:
    """Compare metric medians across flowcells and lanes to surface batch effects."""
    alerts: list[BatchEffectAlert] = []
    if len(samples) < 4:
        return alerts

    groupings: list[tuple[str, dict[str, list[SampleCohortEntry]]]] = []
    by_flowcell: dict[str, list[SampleCohortEntry]] = {}
    by_lane: dict[str, list[SampleCohortEntry]] = {}
    for sample in samples:
        if sample.flowcell_id != "unknown":
            by_flowcell.setdefault(sample.flowcell_id, []).append(sample)
        if sample.lane is not None:
            lane_key = (
                f"{sample.flowcell_id}:L{sample.lane}"
                if sample.flowcell_id != "unknown"
                else f"L{sample.lane}"
            )
            by_lane.setdefault(lane_key, []).append(sample)

    groupings.append(("flowcell", by_flowcell))
    groupings.append(("lane", by_lane))

    for group_by, groups in groupings:
        valid_groups = {k: v for k, v in groups.items() if len(v) >= 2}
        if len(valid_groups) < 2:
            continue

        for metric, min_delta in _BATCH_MIN_DELTA.items():
            group_medians: dict[str, float] = {}
            for gname, gsamples in sorted(valid_groups.items()):
                vals = [s.metrics[metric] for s in gsamples if metric in s.metrics]
                if len(vals) >= 2:
                    group_medians[gname] = round(statistics.median(vals), 4)
            if len(group_medians) < 2:
                continue
            hi_group = max(group_medians, key=lambda k: group_medians[k])
            lo_group = min(group_medians, key=lambda k: group_medians[k])
            delta = group_medians[hi_group] - group_medians[lo_group]
            if delta >= min_delta:
                alerts.append(
                    BatchEffectAlert(
                        group_by=group_by,
                        metric=metric,
                        group_medians=group_medians,
                        max_delta=delta,
                        message=(
                            f"{group_by.capitalize()} batch effect on {metric}: "
                            f"{hi_group} ({group_medians[hi_group]:.3f}) vs "
                            f"{lo_group} ({group_medians[lo_group]:.3f}), delta={delta:.3f}."
                        ),
                    )
                )
    return alerts


def _detect_qc_drift(samples: Sequence[SampleCohortEntry]) -> list[DriftAlert]:
    """Track monotonic QC drift across ordered runs or sequential samples."""
    if len(samples) < 5:
        return []

    has_runs = all(s.run_number is not None for s in samples)
    if has_runs and len({s.run_number for s in samples}) >= 4:
        ordered = sorted(samples, key=lambda s: (s.run_number or 0, s.sample_name))
        xs = [float(s.run_number or 0) for s in ordered]
    else:
        ordered = list(samples)
        xs = [float(i) for i in range(len(ordered))]

    alerts: list[DriftAlert] = []
    for metric, min_span in _DRIFT_MIN_SPAN.items():
        pairs = [(x, s.metrics[metric]) for x, s in zip(xs, ordered) if metric in s.metrics]
        if len(pairs) < 5:
            continue
        mx = [p[0] for p in pairs]
        my = [p[1] for p in pairs]
        span = max(my) - min(my)
        if span < min_span:
            continue
        rho = _spearman_rho(mx, my)
        if abs(rho) >= 0.75:
            direction = "increasing" if rho > 0 else "decreasing"
            alerts.append(
                DriftAlert(
                    metric=metric,
                    spearman_rho=rho,
                    span=span,
                    direction=direction,
                    message=(
                        f"Monotonic {direction} QC drift on {metric} across runs "
                        f"(Spearman rho={rho:.2f}, span={span:.3f})."
                    ),
                )
            )
    return alerts


def analyze_cohort_entries(
    samples: list[SampleCohortEntry],
    z_threshold: float = 3.5,
) -> CohortReport:
    """Compute robust z-scores, outlier flags, batch effects, and QC drift on sample entries."""
    if not samples:
        return CohortReport(
            schema_version="2.0",
            autobiopipe_version=__version__,
            sample_count=0,
            z_threshold=z_threshold,
            summary="No samples provided for cohort analysis.",
        )

    all_metrics = sorted({m for s in samples for m in s.metrics})
    cohort_medians: dict[str, float] = {}

    for metric in all_metrics:
        present_indices = [i for i, s in enumerate(samples) if metric in s.metrics]
        vals = [samples[i].metrics[metric] for i in present_indices]
        med, z_vals = compute_robust_z_scores(vals, metric_name=metric)
        cohort_medians[metric] = round(med, 6)
        for idx, z in zip(present_indices, z_vals):
            sample = samples[idx]
            sample.z_scores[metric] = z
            if abs(z) >= z_threshold:
                sample.flagged_metrics.append(
                    MetricOutlier(
                        metric=metric,
                        value=sample.metrics[metric],
                        cohort_median=med,
                        robust_z=z,
                        direction="high" if z > 0 else "low",
                    )
                )

    outlier_names: list[str] = []
    for sample in samples:
        if sample.z_scores:
            sample.outlier_score = max(abs(z) for z in sample.z_scores.values())
        sample.flagged_metrics.sort(key=lambda m: abs(m.robust_z), reverse=True)
        if sample.flagged_metrics:
            sample.is_outlier = True
            outlier_names.append(sample.sample_name)

    batch_effects = _detect_batch_effects(samples)
    drift_alerts = _detect_qc_drift(samples)

    summary_parts = [f"Analyzed {len(samples)} samples"]
    if outlier_names:
        summary_parts.append(f"{len(outlier_names)} outlier sample(s) flagged")
    else:
        summary_parts.append("no cohort outliers detected")
    if batch_effects:
        summary_parts.append(f"{len(batch_effects)} batch effect(s)")
    if drift_alerts:
        summary_parts.append(f"{len(drift_alerts)} drift trend(s)")

    return CohortReport(
        schema_version="2.0",
        autobiopipe_version=__version__,
        sample_count=len(samples),
        z_threshold=z_threshold,
        samples=samples,
        outlier_samples=outlier_names,
        cohort_medians=cohort_medians,
        batch_effects=batch_effects,
        drift_alerts=drift_alerts,
        summary="; ".join(summary_parts) + ".",
    )


def run_cohort(
    inputs: Sequence[Path],
    config: Optional[AutoBioPipeConfig] = None,
    z_threshold: float = 3.5,
) -> CohortReport:
    """Run cohort analysis over a list of FASTQ/FASTA files or saved JSON reports."""
    resolved_config = config or load_config()
    entries: list[SampleCohortEntry] = []
    for raw_path in inputs:
        path = Path(raw_path).expanduser().resolve()
        if not path.exists():
            raise FileNotFoundError(f"Input not found: {path}")
        if path.suffix.lower() == ".json":
            entries.append(_extract_entry_from_json(path))
        else:
            entries.append(_extract_entry_from_sequence(path, resolved_config))
    return analyze_cohort_entries(entries, z_threshold=z_threshold)


def write_cohort_json(report: CohortReport, output_path: Path) -> Path:
    """Write cohort report JSON to disk."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as handle:
        json.dump(report.as_dict(), handle, indent=2)
    return out


def write_cohort_csv(report: CohortReport, output_path: Path) -> Path:
    """Write per-sample cohort table to CSV."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    metric_keys = sorted(report.cohort_medians.keys())
    fieldnames = [
        "sample_name",
        "overall_status",
        "inferred_assay",
        "flowcell_id",
        "lane",
        "is_outlier",
        "outlier_score",
        "flagged_metrics",
    ] + metric_keys
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for sample in report.samples:
            row: dict[str, Any] = {
                "sample_name": sample.sample_name,
                "overall_status": sample.overall_status,
                "inferred_assay": sample.inferred_assay,
                "flowcell_id": sample.flowcell_id,
                "lane": sample.lane if sample.lane is not None else "",
                "is_outlier": sample.is_outlier,
                "outlier_score": round(sample.outlier_score, 3),
                "flagged_metrics": "; ".join(
                    f"{m.metric}({m.direction},z={m.robust_z:.1f})"
                    for m in sample.flagged_metrics
                ),
            }
            for key in metric_keys:
                val = sample.metrics.get(key)
                row[key] = round(val, 6) if val is not None else ""
            writer.writerow(row)
    return out


def print_cohort_report(report: CohortReport, console: Optional[Console] = None) -> None:
    """Render a cohort summary table to the terminal."""
    rich_console = console or Console()
    border = "yellow" if (report.outlier_samples or report.batch_effects or report.drift_alerts) else "green"
    rich_console.print(
        Panel(
            f"[bold]Samples:[/bold] {report.sample_count}\n"
            f"[bold]Outliers (|z| >= {report.z_threshold}):[/bold] {len(report.outlier_samples)}\n"
            f"[bold]Summary:[/bold] {report.summary}",
            title="AutoBioPipe Cohort QC",
            border_style=border,
        )
    )

    table = Table(title="Cohort Samples")
    table.add_column("Sample", style="bold cyan")
    table.add_column("Status")
    table.add_column("Assay")
    table.add_column("Flowcell / Lane")
    table.add_column("Max |z|")
    table.add_column("Outlier Flags")
    for s in report.samples:
        fc_lane = f"{s.flowcell_id}:L{s.lane}" if s.lane is not None else s.flowcell_id
        flags = (
            ", ".join(f"{m.metric} ({m.direction}, z={m.robust_z:+.1f})" for m in s.flagged_metrics)
            if s.flagged_metrics
            else "none"
        )
        outlier_style = "bold red" if s.is_outlier else "green"
        table.add_row(
            s.sample_name,
            s.overall_status,
            s.inferred_assay,
            fc_lane,
            f"[{outlier_style}]{s.outlier_score:.2f}[/{outlier_style}]",
            flags,
        )
    rich_console.print(table)

    if report.batch_effects:
        for alert in report.batch_effects:
            rich_console.print(f"[yellow]Batch effect:[/yellow] {alert.message}")
    if report.drift_alerts:
        for alert in report.drift_alerts:
            rich_console.print(f"[yellow]QC drift:[/yellow] {alert.message}")
