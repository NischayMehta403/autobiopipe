"""End-to-end streaming orchestration for the AutoBioPipe QC pipeline."""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from autobiopipe.assays import resolve_assay_profile
from autobiopipe.biology import analyze_biology
from autobiopipe.config import AutoBioPipeConfig, load_config
from autobiopipe.contamination import screen_contamination
from autobiopipe.decision import DecisionEngine, DecisionReport
from autobiopipe.detect import DetectionResult, detect_file
from autobiopipe.forensics import analyze_forensics
from autobiopipe.parser import parse_file
from autobiopipe.qc import QCResult, StreamingQCAccumulator
from autobiopipe.remediation import generate_fix_commands
from autobiopipe.report import (
    print_terminal_report,
    write_csv_report,
    write_json_report,
    write_pdf_report,
)
from autobiopipe.visualization import VisualizationArtifacts, generate_visualizations

logger = logging.getLogger(__name__)


@dataclass
class PipelineResult:
    """Result bundle for a pipeline execution."""

    input_file: Path
    output_dir: Path
    detection: DetectionResult
    qc_result: QCResult
    decision: DecisionReport
    visualizations: Optional[VisualizationArtifacts]
    output_json: Optional[Path]
    output_csv: Optional[Path]
    output_pdf: Optional[Path]
    stage_timings: dict[str, float] = field(default_factory=dict)
    elapsed_seconds: float = 0.0


def run_pipeline(
    input_file: Path,
    output_dir: Optional[Path] = None,
    config: Optional[AutoBioPipeConfig] = None,
    assay: Optional[str] = None,
    write_reports: bool = True,
    print_report: bool = True,
) -> PipelineResult:
    """Run detection, single-pass streaming QC, forensics, contamination, and reporting."""
    resolved_config = config or load_config()
    resolved_input = Path(input_file).expanduser().resolve()
    resolved_output_dir = Path(output_dir or resolved_config.pipeline.output_dir)
    if write_reports:
        resolved_output_dir.mkdir(parents=True, exist_ok=True)

    requested_assay = assay if assay is not None else resolved_config.pipeline.assay

    logger.info("Starting pipeline for %s", resolved_input)
    overall_start = time.perf_counter()
    timings: dict[str, float] = {}

    detect_start = time.perf_counter()
    detection = detect_file(resolved_input)
    timings["detect"] = time.perf_counter() - detect_start
    logger.info("Detection completed in %.3fs: %s", timings["detect"], detection.summary())
    if detection.file_type == "unknown":
        raise ValueError(f"Unable to determine file type for '{resolved_input.name}'")

    # Single-pass streaming parse + online QC stats + HLL + Algorithm R reservoir
    stream_start = time.perf_counter()
    accumulator = StreamingQCAccumulator(
        file_name=resolved_input.name,
        file_type=detection.file_type,
        quality_threshold=resolved_config.qc.min_avg_quality,
        reservoir_size=resolved_config.pipeline.reservoir_size,
    )
    record_stream = parse_file(
        resolved_input,
        detection.file_type,
        max_records=resolved_config.pipeline.max_records,
    )
    for record in record_stream:
        accumulator.update(record)
    stream_elapsed = time.perf_counter() - stream_start

    finalize_start = time.perf_counter()
    bundle = accumulator.finalize(run_screening=True)
    qc_result = bundle.qc_result
    finalize_elapsed = time.perf_counter() - finalize_start

    timings["parse"] = stream_elapsed
    timings["qc"] = finalize_elapsed
    logger.info(
        "Streamed %d records (reservoir=%d) in %.3fs",
        qc_result.total_records,
        len(bundle.reservoir),
        time.perf_counter() - stream_start,
    )

    forensics_start = time.perf_counter()
    qc_result.forensics = analyze_forensics(bundle)
    assay_profile = resolve_assay_profile(
        requested_assay,
        inferred_assay=qc_result.forensics.inferred_assay,
    )
    qc_result.assay_used = assay_profile.name
    timings["forensics"] = time.perf_counter() - forensics_start
    logger.info(
        "Forensics completed in %.3fs (assay=%s, inferred=%s)",
        timings["forensics"],
        assay_profile.name,
        qc_result.forensics.inferred_assay,
    )

    contamination_start = time.perf_counter()
    qc_result.contamination = screen_contamination(bundle.reservoir)
    qc_result.warnings.extend(qc_result.contamination.warnings)
    timings["contamination"] = time.perf_counter() - contamination_start

    biology_start = time.perf_counter()
    qc_result.biology = analyze_biology(
        bundle.reservoir,
        resolved_config.biology,
        file_type=detection.file_type,
        duplicate_fraction_override=qc_result.duplicate_fraction,
    )
    qc_result.sequence_scale = qc_result.biology.sequence_scale
    qc_result.warnings.extend(qc_result.biology.warnings)
    timings["biology"] = time.perf_counter() - biology_start
    logger.info(
        "Biological interpretation completed in %.3fs (%s, %s)",
        timings["biology"],
        qc_result.sequence_scale,
        qc_result.biology.inferred_organism_type,
    )

    visualizations: Optional[VisualizationArtifacts] = None
    visualization_start = time.perf_counter()
    if write_reports and resolved_config.visualization.enabled:
        visualizations = generate_visualizations(
            bundle.reservoir,
            qc_result,
            resolved_output_dir,
            resolved_config.visualization,
        )
    timings["visualization"] = time.perf_counter() - visualization_start
    logger.info("Visualization completed in %.3fs", timings["visualization"])

    decision_start = time.perf_counter()
    fix_commands = generate_fix_commands(detection, qc_result, assay_profile)
    decision = DecisionEngine(config=resolved_config).evaluate(
        qc_result,
        fix_commands=fix_commands,
    )
    timings["decision"] = time.perf_counter() - decision_start
    logger.info(
        "Decision stage completed in %.3fs with status %s (%s)",
        timings["decision"],
        decision.overall_status,
        decision.assay_profile,
    )

    output_json: Optional[Path] = None
    output_csv: Optional[Path] = None
    output_pdf: Optional[Path] = None
    report_start = time.perf_counter()
    if write_reports:
        output_stem = resolved_input.name
        output_json = resolved_output_dir / f"{output_stem}_report.json"
        output_csv = resolved_output_dir / f"{output_stem}_report.csv"
        output_pdf = resolved_output_dir / f"{output_stem}_report.pdf"
        write_json_report(detection, qc_result, decision, visualizations, output_json)
        write_csv_report(detection, qc_result, decision, visualizations, output_csv)
        write_pdf_report(detection, qc_result, decision, visualizations, output_pdf)
    if print_report:
        print_terminal_report(detection, qc_result, decision, visualizations)
    timings["report"] = time.perf_counter() - report_start
    logger.info("Reporting completed in %.3fs", timings["report"])

    elapsed_seconds = time.perf_counter() - overall_start
    logger.info("Pipeline finished in %.3fs", elapsed_seconds)
    return PipelineResult(
        input_file=resolved_input,
        output_dir=resolved_output_dir,
        detection=detection,
        qc_result=qc_result,
        decision=decision,
        visualizations=visualizations,
        output_json=output_json,
        output_csv=output_csv,
        output_pdf=output_pdf,
        stage_timings=timings,
        elapsed_seconds=elapsed_seconds,
    )
