"""Typer CLI entrypoint for AutoBioPipe."""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path
from typing import List, Optional

import typer
from rich.console import Console

from autobiopipe._version import __version__
from autobiopipe.assays import SUPPORTED_ASSAYS
from autobiopipe.config import load_config
from autobiopipe.detect import detect_file
from autobiopipe.forensics import analyze_forensics
from autobiopipe.mcp_server import serve_stdio
from autobiopipe.ml.cohort import (
    print_cohort_report,
    run_cohort,
    write_cohort_csv,
    write_cohort_json,
)
from autobiopipe.parser import parse_file
from autobiopipe.pipeline import run_pipeline
from autobiopipe.qc import run_qc_streaming
from autobiopipe.report import _json_ready, print_saved_report
from autobiopipe.schema import get_schema

app = typer.Typer(
    name="autobio",
    add_completion=False,
    help="Assay-aware QC, library forensics, and contamination screening for FASTA/FASTQ files.",
)
console = Console()


def _configure_logging(verbose: bool) -> None:
    """Configure root logging for the CLI."""
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s | %(levelname)-8s | %(name)s | %(message)s",
    )
    logging.getLogger("matplotlib").setLevel(logging.WARNING)


@app.command("run")
def run_command(
    input_file: Path = typer.Argument(..., help="Path to the FASTA or FASTQ input file."),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        help="Directory for generated reports.",
    ),
    config: Optional[Path] = typer.Option(
        None,
        "--config",
        "-c",
        help="Path to a TOML configuration file.",
    ),
    assay: str = typer.Option(
        "auto",
        "--assay",
        "-a",
        help=f"Assay profile ({', '.join(SUPPORTED_ASSAYS)}).",
    ),
    verbose: bool = typer.Option(False, "--verbose", "-v", help="Enable debug logging."),
) -> None:
    """Run the full AutoBioPipe pipeline."""
    _configure_logging(verbose)
    try:
        resolved_config = load_config(config) if config else load_config()
        if verbose:
            resolved_config.pipeline.verbose = True
        result = run_pipeline(
            input_file=input_file,
            output_dir=output_dir or resolved_config.pipeline.output_dir,
            config=resolved_config,
            assay=assay,
        )
    except Exception as exc:
        console.print(f"[red]Pipeline failed:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    if result.decision.overall_status == "FAIL":
        raise typer.Exit(code=2)


@app.command("forensics")
def forensics_command(
    input_file: Path = typer.Argument(..., help="Path to a FASTA or FASTQ file."),
    max_records: int = typer.Option(
        50_000,
        "--max-records",
        "-n",
        help="Maximum reads to sample for forensics.",
    ),
    as_json: bool = typer.Option(False, "--json", help="Print forensics as JSON."),
) -> None:
    """Infer platform, chemistry, Phred encoding, adapters, read structure, and assay."""
    try:
        detection = detect_file(input_file)
        if detection.file_type == "unknown":
            raise ValueError(f"Unable to determine file type for '{input_file.name}'")
        stream = parse_file(input_file, detection.file_type, max_records=max_records)
        bundle = run_qc_streaming(stream, file_name=input_file.name, file_type=detection.file_type)
        forensics = analyze_forensics(bundle)
    except Exception as exc:
        console.print(f"[red]Forensics failed:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    if as_json:
        typer.echo(json.dumps(_json_ready(forensics), indent=2))
        return

    console.print(f"Inferred assay: {forensics.inferred_assay} ({forensics.assay_confidence})")
    console.print(f"Platform: {forensics.platform} | Chemistry: {forensics.chemistry}")
    console.print(f"Quality: {forensics.phred_encoding} ({forensics.quality_binning})")
    console.print(f"Adapter kit: {forensics.adapter_kit} ({forensics.adapter_fraction:.1%})")
    console.print(f"Read structure: {forensics.read_structure}")
    if forensics.bisulfite_converted:
        console.print(f"Bisulfite converted: yes ({forensics.bisulfite_strand})")
    for line in forensics.assay_evidence:
        console.print(f"  - {line}")


@app.command("cohort")
def cohort_command(
    inputs: List[Path] = typer.Argument(..., help="FASTQ/FASTA files or saved JSON reports."),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        help="Directory for cohort JSON and CSV reports.",
    ),
    config: Optional[Path] = typer.Option(
        None,
        "--config",
        "-c",
        help="Path to a TOML configuration file.",
    ),
    assay: str = typer.Option("auto", "--assay", "-a", help="Assay profile for raw sequence inputs."),
    z_threshold: float = typer.Option(
        3.5,
        "--z-threshold",
        "-z",
        help="Modified robust z-score threshold for outlier flagging.",
    ),
) -> None:
    """Flag outlier samples, flowcell/lane batch effects, and QC drift across a cohort."""
    try:
        resolved_config = load_config(config) if config else load_config()
        resolved_config.pipeline.assay = assay
        report = run_cohort(inputs, config=resolved_config, z_threshold=z_threshold)
        print_cohort_report(report, console=console)
        if output_dir is not None:
            out_dir = Path(output_dir)
            write_cohort_json(report, out_dir / "cohort_report.json")
            write_cohort_csv(report, out_dir / "cohort_report.csv")
    except Exception as exc:
        console.print(f"[red]Cohort analysis failed:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    if report.outlier_samples:
        raise typer.Exit(code=2)


@app.command("detect")
def detect_command(
    input_file: Path = typer.Argument(..., help="Path to the FASTA or FASTQ input file."),
) -> None:
    """Detect file type, compression, and pairing layout."""
    try:
        result = detect_file(input_file)
    except Exception as exc:
        console.print(f"[red]Detection failed:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    console.print(result.summary())
    for warning in result.warnings:
        console.print(f"[yellow]Warning:[/yellow] {warning}")


@app.command("report")
def report_command(
    json_file: Path = typer.Argument(..., help="Path to a JSON report generated by AutoBioPipe."),
) -> None:
    """Render a saved JSON report to the terminal."""
    try:
        print_saved_report(json_file)
    except Exception as exc:
        console.print(f"[red]Report rendering failed:[/red] {exc}")
        raise typer.Exit(code=1) from exc


@app.command("schema")
def schema_command(
    kind: str = typer.Option("report", "--kind", "-k", help="Schema kind: 'report' or 'cohort'."),
) -> None:
    """Print the strict JSON Schema for AutoBioPipe reports."""
    try:
        schema = get_schema(kind)
    except Exception as exc:
        console.print(f"[red]Schema error:[/red] {exc}")
        raise typer.Exit(code=1) from exc
    typer.echo(json.dumps(schema, indent=2))


@app.command("mcp")
def mcp_command() -> None:
    """Start the AutoBioPipe MCP server over stdio."""
    serve_stdio()


@app.command("version")
def version_command() -> None:
    """Print AutoBioPipe version information."""
    console.print(f"AutoBioPipe {__version__}")
    console.print(f"Python {sys.version.split()[0]}")


if __name__ == "__main__":
    app()
