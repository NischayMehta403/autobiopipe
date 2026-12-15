"""Terminal and file report generation for AutoBioPipe."""

from __future__ import annotations

import csv
from html import escape as _html_escape
import json
from dataclasses import asdict, is_dataclass
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any, Mapping, Optional

from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from autobiopipe._version import __version__
from autobiopipe.decision import DecisionReport, Severity
from autobiopipe.detect import DetectionResult
from autobiopipe.qc import QCResult
from autobiopipe.visualization import VisualizationArtifacts

try:
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.lib.units import mm
    from reportlab.platypus import (
        Paragraph,
        SimpleDocTemplate,
        Spacer,
        Table as PdfTable,
        TableStyle,
    )

    REPORTLAB_AVAILABLE = True
except ImportError:  # pragma: no cover
    REPORTLAB_AVAILABLE = False


SCHEMA_VERSION = "2.0"
STATUS_COLORS = {"PASS": "green", "WARNING": "yellow", "FAIL": "red"}
SEVERITY_COLORS = {
    Severity.INFO: "cyan",
    Severity.WARNING: "yellow",
    Severity.CRITICAL: "red",
}


def _json_ready(value: Any) -> Any:
    """Recursively convert objects into JSON-serializable values."""
    if is_dataclass(value):
        return _json_ready(asdict(value))
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(item) for item in value]
    return value


def _status_color(status: str) -> str:
    return STATUS_COLORS.get(status, "white")


def _pdf_escape(text: str) -> str:  # pragma: no cover
    return text.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def _write_basic_pdf(output_path: Path, lines: list[str]) -> Path:  # pragma: no cover
    """Write a minimal PDF without external dependencies."""
    content_lines = ["BT", "/F1 11 Tf", "50 790 Td"]
    for index, line in enumerate(lines):
        if index:
            content_lines.append("0 -14 Td")
        content_lines.append(f"({_pdf_escape(line)}) Tj")
    content_lines.append("ET")
    content = "\n".join(content_lines).encode("latin-1", errors="replace")

    objects = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Count 1 /Kids [3 0 R] >>",
        (
            b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595 842] "
            b"/Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>"
        ),
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
        f"<< /Length {len(content)} >>\nstream\n".encode("ascii") + content + b"\nendstream",
    ]

    pdf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for index, obj in enumerate(objects, start=1):
        offsets.append(len(pdf))
        pdf.extend(f"{index} 0 obj\n".encode("ascii"))
        pdf.extend(obj)
        pdf.extend(b"\nendobj\n")

    xref_offset = len(pdf)
    pdf.extend(f"xref\n0 {len(objects) + 1}\n".encode("ascii"))
    pdf.extend(b"0000000000 65535 f \n")
    for offset in offsets[1:]:
        pdf.extend(f"{offset:010d} 00000 n \n".encode("ascii"))
    pdf.extend(
        (
            f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\n"
            f"startxref\n{xref_offset}\n%%EOF\n"
        ).encode("ascii")
    )
    output_path.write_bytes(pdf)
    return output_path


def print_terminal_report(
    detection: DetectionResult,
    qc_result: QCResult,
    decision: DecisionReport,
    visualizations: Optional[VisualizationArtifacts],
    console: Optional[Console] = None,
) -> None:
    """Render a Rich terminal report."""
    rich_console = console or Console()
    status_color = _status_color(decision.overall_status)

    rich_console.print(
        Panel(
            f"[bold]File:[/bold] {detection.file_path.name}\n"
            f"[bold]Assay Profile:[/bold] {decision.assay_display_name} ({decision.assay_profile})\n"
            f"[bold]Status:[/bold] [{status_color}]{decision.overall_status}[/{status_color}]\n"
            f"[bold]Summary:[/bold] {decision.summary}",
            title="AutoBioPipe QC Report",
            border_style=status_color,
        )
    )

    if qc_result.forensics is not None:
        forensics = qc_result.forensics
        forensics_table = Table(title="Library Forensics")
        forensics_table.add_column("Property", style="bold cyan")
        forensics_table.add_column("Inferred Value")
        forensics_table.add_row("Inferred assay", f"{forensics.inferred_assay} ({forensics.assay_confidence} confidence)")
        forensics_table.add_row("Platform", forensics.platform)
        forensics_table.add_row("Chemistry", forensics.chemistry)
        forensics_table.add_row("Quality encoding", f"{forensics.phred_encoding} ({forensics.quality_binning})")
        forensics_table.add_row("Adapter kit", f"{forensics.adapter_kit} ({forensics.adapter_fraction:.1%} of reads)")
        forensics_table.add_row("Read structure", forensics.read_structure)
        if forensics.bisulfite_converted:
            forensics_table.add_row("Bisulfite", f"yes ({forensics.bisulfite_strand})")
        rich_console.print(forensics_table)

    qc_table = Table(title="QC Metrics")
    qc_table.add_column("Metric", style="bold cyan")
    qc_table.add_column("Value")
    qc_table.add_row("Total records", str(qc_result.total_records))
    qc_table.add_row("GC mean", f"{qc_result.gc.mean:.2f}%")
    qc_table.add_row("Length mean", f"{qc_result.length.mean:.2f}")
    qc_table.add_row("Length CV", f"{qc_result.length.coefficient_of_variation:.3f}")
    qc_table.add_row("N fraction", f"{qc_result.n_fraction:.2%}")
    qc_table.add_row("Duplication (HLL)", f"{qc_result.duplicate_fraction:.2%}")
    qc_table.add_row("Sequence scale", qc_result.sequence_scale)
    if qc_result.quality is not None:
        qc_table.add_row(
            "Mean quality",
            f"{qc_result.quality.mean_per_read:.2f} ({qc_result.quality.phred_encoding})",
        )
        qc_table.add_row(
            "Reads below threshold",
            (
                f"{qc_result.quality.reads_below_threshold} "
                f"({qc_result.quality.reads_below_threshold_pct:.1f}%)"
            ),
        )
    if qc_result.screening is not None:
        qc_table.add_row("Poly-G tails", f"{qc_result.screening.poly_g_fraction:.2%}")
        qc_table.add_row("Adapter reads", f"{qc_result.screening.adapter_fraction:.2%}")
    rich_console.print(qc_table)

    if qc_result.contamination is not None and qc_result.contamination.targets:
        contam_table = Table(title="Contamination Screening (21-mer sketches)")
        contam_table.add_column("Target", style="bold cyan")
        contam_table.add_column("Status")
        contam_table.add_column("Matched Reads")
        contam_table.add_column("Unique K-mers")
        for hit in qc_result.contamination.targets:
            color = "red" if hit.status == "high" else ("yellow" if hit.status == "detected" else "green")
            contam_table.add_row(
                hit.display_name,
                f"[{color}]{hit.status}[/{color}]",
                f"{hit.matched_reads} ({hit.matched_fraction:.2%})",
                str(hit.unique_kmers_hit),
            )
        rich_console.print(contam_table)

    findings_table = Table(title="Findings")
    findings_table.add_column("Rule", style="bold")
    findings_table.add_column("Severity")
    findings_table.add_column("Metric")
    findings_table.add_column("Message")
    findings_table.add_column("Next step")
    if decision.findings:
        for finding in decision.findings:
            findings_table.add_row(
                finding.rule_id,
                f"[{SEVERITY_COLORS[finding.severity]}]{finding.severity.value}[/{SEVERITY_COLORS[finding.severity]}]",
                finding.metric,
                finding.message,
                finding.next_step or finding.recommendation,
            )
    else:
        findings_table.add_row("-", "INFO", "-", "No rule-based findings.", "No action required.")
    rich_console.print(findings_table)

    if decision.fix_commands:
        fix_lines = [
            f"[bold cyan]{cmd.tool}[/bold cyan] ({cmd.reason}):\n  {cmd.command}"
            for cmd in decision.fix_commands
        ]
        rich_console.print(Panel("\n\n".join(fix_lines), title="Suggested Fix Commands", border_style="cyan"))

    if visualizations is not None:
        plot_table = Table(title="Generated Plots")
        plot_table.add_column("Plot", style="bold cyan")
        plot_table.add_column("Path")
        plot_table.add_row("GC distribution", str(visualizations.gc_distribution))
        plot_table.add_row("Length distribution", str(visualizations.length_distribution))
        plot_table.add_row("Quality profile", str(visualizations.quality_profile))
        rich_console.print(plot_table)


def build_report_payload(
    detection: DetectionResult,
    qc_result: QCResult,
    decision: DecisionReport,
    visualizations: Optional[VisualizationArtifacts],
) -> dict[str, Any]:
    """Build the canonical structured report dictionary."""
    qc_dict = _json_ready(qc_result)
    # Keep JSON compact by excluding raw 1% plotting helpers from top-level qc dump
    qc_dict.pop("gc_fine_histogram", None)
    qc_dict.pop("length_counts", None)
    return {
        "schema_version": SCHEMA_VERSION,
        "autobiopipe_version": __version__,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "detection": _json_ready(detection),
        "qc": qc_dict,
        "decision": _json_ready(decision.as_dict()),
        "visualizations": _json_ready(visualizations) if visualizations is not None else None,
    }


def write_json_report(
    detection: DetectionResult,
    qc_result: QCResult,
    decision: DecisionReport,
    visualizations: Optional[VisualizationArtifacts],
    output_path: Path,
) -> Path:
    """Write a JSON report to disk."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        json.dump(
            build_report_payload(detection, qc_result, decision, visualizations),
            handle,
            indent=2,
        )
    return output_path


def write_csv_report(
    detection: DetectionResult,
    qc_result: QCResult,
    decision: DecisionReport,
    visualizations: Optional[VisualizationArtifacts],
    output_path: Path,
) -> Path:
    """Write a CSV report with detection, forensics, QC, contamination, and finding sections."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["section", "field", "value"])
        writer.writerow(["detection", "file_type", detection.file_type])
        writer.writerow(["detection", "is_compressed", detection.is_compressed])
        writer.writerow(["detection", "sequencing_type", detection.sequencing_type])
        writer.writerow(["detection", "confidence", detection.confidence])
        writer.writerow(["qc", "total_records", qc_result.total_records])
        writer.writerow(["qc", "gc_mean", f"{qc_result.gc.mean:.4f}"])
        writer.writerow(["qc", "length_mean", f"{qc_result.length.mean:.4f}"])
        writer.writerow(["qc", "length_cv", f"{qc_result.length.coefficient_of_variation:.4f}"])
        writer.writerow(["qc", "n_fraction", f"{qc_result.n_fraction:.6f}"])
        writer.writerow(["qc", "duplicate_fraction", f"{qc_result.duplicate_fraction:.4f}"])
        writer.writerow(["qc", "sequence_scale", qc_result.sequence_scale])
        writer.writerow(["qc", "assay_used", qc_result.assay_used])
        if qc_result.quality is not None:
            writer.writerow(["qc", "mean_quality", f"{qc_result.quality.mean_per_read:.4f}"])
            writer.writerow(["qc", "phred_encoding", qc_result.quality.phred_encoding])
            writer.writerow(
                ["qc", "reads_below_threshold_pct", f"{qc_result.quality.reads_below_threshold_pct:.4f}"]
            )
        if qc_result.forensics is not None:
            writer.writerow(["forensics", "inferred_assay", qc_result.forensics.inferred_assay])
            writer.writerow(["forensics", "platform", qc_result.forensics.platform])
            writer.writerow(["forensics", "chemistry", qc_result.forensics.chemistry])
            writer.writerow(["forensics", "adapter_kit", qc_result.forensics.adapter_kit])
            writer.writerow(["forensics", "read_structure", qc_result.forensics.read_structure])
            writer.writerow(["forensics", "bisulfite_converted", qc_result.forensics.bisulfite_converted])
        if qc_result.screening is not None:
            writer.writerow(["screening", "adapter_fraction", f"{qc_result.screening.adapter_fraction:.4f}"])
            writer.writerow(["screening", "poly_g_fraction", f"{qc_result.screening.poly_g_fraction:.4f}"])
            writer.writerow(["screening", "random_sequence_score", f"{qc_result.screening.random_sequence_score:.4f}"])
        if qc_result.contamination is not None:
            for hit in qc_result.contamination.targets:
                writer.writerow(["contamination", hit.target, f"{hit.status} ({hit.matched_fraction:.4f})"])
        if qc_result.biology is not None:
            writer.writerow(["biology", "inferred_organism_type", qc_result.biology.inferred_organism_type])
            writer.writerow(["biology", "gc_context", qc_result.biology.gc_context])
            writer.writerow(["biology", "coding_potential_classification", qc_result.biology.coding_potential_classification])
            writer.writerow(["biology", "gc_skew_mean_abs", f"{qc_result.biology.gc_skew_mean_abs:.4f}"])
        if visualizations is not None:
            writer.writerow(["visualization", "gc_distribution", str(visualizations.gc_distribution)])
            writer.writerow(["visualization", "length_distribution", str(visualizations.length_distribution)])
            writer.writerow(["visualization", "quality_profile", str(visualizations.quality_profile)])
        for cmd in decision.fix_commands:
            writer.writerow(["fix_command", cmd.tool, cmd.command])
        writer.writerow([])
        writer.writerow(
            [
                "findings",
                "rule_id",
                "severity",
                "metric",
                "message",
                "recommendation",
                "possible_cause",
                "next_step",
                "validation_method",
                "value",
                "threshold",
            ]
        )
        for finding in decision.findings:
            writer.writerow(
                [
                    "finding",
                    finding.rule_id,
                    finding.severity.value,
                    finding.metric,
                    finding.message,
                    finding.recommendation,
                    finding.possible_cause,
                    finding.next_step,
                    finding.validation_method,
                    finding.value,
                    finding.threshold,
                ]
            )

    return output_path


def _pdf_table(rows: list[list[str]]) -> Any:  # pragma: no cover
    table = PdfTable(rows)
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1F4E79")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#C7D5E0")),
                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F4F8FB")]),
                ("LEFTPADDING", (0, 0), (-1, -1), 6),
                ("RIGHTPADDING", (0, 0), (-1, -1), 6),
                ("TOPPADDING", (0, 0), (-1, -1), 4),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
            ]
        )
    )
    return table


def write_pdf_report(
    detection: DetectionResult,
    qc_result: QCResult,
    decision: DecisionReport,
    visualizations: Optional[VisualizationArtifacts],
    output_path: Path,
) -> Path:
    """Write a PDF summary report."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if not REPORTLAB_AVAILABLE:  # pragma: no cover
        lines = [
            "AutoBioPipe QC Report",
            f"File: {detection.file_path.name}",
            f"Assay: {decision.assay_display_name} ({decision.assay_profile})",
            f"Status: {decision.overall_status}",
            f"Summary: {decision.summary}",
            f"File type: {detection.file_type}",
            f"Total records: {qc_result.total_records}",
            f"GC mean: {qc_result.gc.mean:.2f}%",
            f"Length mean: {qc_result.length.mean:.2f}",
            f"Duplication: {qc_result.duplicate_fraction:.2%}",
            f"N fraction: {qc_result.n_fraction:.2%}",
        ]
        if qc_result.forensics is not None:
            lines.append(f"Inferred assay: {qc_result.forensics.inferred_assay}")
            lines.append(f"Platform/chemistry: {qc_result.forensics.platform} / {qc_result.forensics.chemistry}")
        for cmd in decision.fix_commands:
            lines.append(f"Fix ({cmd.tool}): {cmd.command}")
        for finding in decision.findings:
            lines.append(f"{finding.rule_id} [{finding.severity.value}] {finding.message}")
        return _write_basic_pdf(output_path, lines)

    document = SimpleDocTemplate(
        str(output_path),
        pagesize=A4,
        leftMargin=18 * mm,
        rightMargin=18 * mm,
        topMargin=18 * mm,
        bottomMargin=18 * mm,
    )
    styles = getSampleStyleSheet()
    title_style = ParagraphStyle(
        "AutoBioPipeTitle",
        parent=styles["Heading1"],
        textColor=colors.HexColor("#1F4E79"),
    )
    elements: list[Any] = [
        Paragraph("AutoBioPipe QC Report", title_style),
        Paragraph(f"File: {_html_escape(detection.file_path.name)}", styles["Normal"]),
        Paragraph(
            f"Assay Profile: {_html_escape(decision.assay_display_name)} ({_html_escape(decision.assay_profile)})",
            styles["Normal"],
        ),
        Paragraph(f"Status: {_html_escape(decision.overall_status)}", styles["Normal"]),
        Paragraph(f"Summary: {_html_escape(decision.summary)}", styles["Normal"]),
        Spacer(1, 6),
        _pdf_table(
            [
                ["QC metric", "Value"],
                ["Total records", str(qc_result.total_records)],
                ["GC mean", f"{qc_result.gc.mean:.2f}%"],
                ["Length mean", f"{qc_result.length.mean:.2f}"],
                ["Duplication (HLL)", f"{qc_result.duplicate_fraction:.2%}"],
                ["N fraction", f"{qc_result.n_fraction:.2%}"],
                [
                    "Mean quality",
                    (
                        f"{qc_result.quality.mean_per_read:.2f} ({qc_result.quality.phred_encoding})"
                        if qc_result.quality
                        else "n/a"
                    ),
                ],
            ]
        ),
        Spacer(1, 8),
    ]
    if qc_result.forensics is not None:
        elements.extend(
            [
                _pdf_table(
                    [
                        ["Forensics", "Value"],
                        ["Inferred assay", qc_result.forensics.inferred_assay],
                        ["Platform", qc_result.forensics.platform],
                        ["Chemistry", qc_result.forensics.chemistry],
                        ["Adapter kit", qc_result.forensics.adapter_kit],
                        ["Read structure", qc_result.forensics.read_structure],
                    ]
                ),
                Spacer(1, 8),
            ]
        )

    finding_rows = [["Rule", "Severity", "Metric", "Message"]]
    for finding in decision.findings:
        finding_rows.append(
            [finding.rule_id, finding.severity.value, finding.metric, finding.message]
        )
    if len(finding_rows) == 1:
        finding_rows.append(["-", "INFO", "-", "No rule-based findings."])
    elements.append(_pdf_table(finding_rows))
    if decision.fix_commands:
        elements.append(Spacer(1, 8))
        for cmd in decision.fix_commands:
            elements.append(
                Paragraph(
                    f"Fix ({_html_escape(cmd.tool)}): {_html_escape(cmd.command)}",
                    styles["Code"],
                )
            )
    document.build(elements)
    return output_path


def print_saved_report(json_file: Path, console: Optional[Console] = None) -> None:
    """Print a previously generated JSON report to the terminal."""
    rich_console = console or Console()
    with Path(json_file).open("r", encoding="utf-8") as handle:
        payload: Mapping[str, Any] = json.load(handle)

    status = str(payload["decision"]["overall_status"])
    panel_color = _status_color(status)
    rich_console.print(
        Panel(
            f"[bold]File:[/bold] {payload['detection']['file_path']}\n"
            f"[bold]Assay:[/bold] {payload['decision'].get('assay_profile', 'generic')}\n"
            f"[bold]Status:[/bold] [{panel_color}]{status}[/{panel_color}]\n"
            f"[bold]Generated:[/bold] {payload['generated_at']}",
            title="Saved AutoBioPipe Report",
            border_style=panel_color,
        )
    )

    if payload.get("visualizations"):
        vis = payload["visualizations"]
        rich_console.print(
            f"Plots: {vis['gc_distribution']}, {vis['length_distribution']}, {vis['quality_profile']}"
        )

    findings_table = Table(title="Findings")
    findings_table.add_column("Rule")
    findings_table.add_column("Severity")
    findings_table.add_column("Metric")
    findings_table.add_column("Message")
    for finding in payload["decision"]["findings"]:
        findings_table.add_row(
            str(finding["rule_id"]),
            str(finding["severity"]),
            str(finding["metric"]),
            str(finding["message"]),
        )
    rich_console.print(findings_table)

    fix_cmds = payload["decision"].get("fix_commands") or []
    if fix_cmds:
        for cmd in fix_cmds:
            rich_console.print(f"[cyan]{cmd['tool']}:[/cyan] {cmd['command']}")
