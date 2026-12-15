"""Stdio Model Context Protocol (MCP) server exposing AutoBioPipe QC tools."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Mapping, Optional, TextIO

from autobiopipe._version import __version__
from autobiopipe.assays import SUPPORTED_ASSAYS
from autobiopipe.config import load_config
from autobiopipe.detect import detect_file
from autobiopipe.forensics import analyze_forensics
from autobiopipe.ml.cohort import run_cohort
from autobiopipe.parser import parse_file
from autobiopipe.pipeline import run_pipeline
from autobiopipe.qc import run_qc_streaming
from autobiopipe.report import _json_ready, build_report_payload
from autobiopipe.schema import get_schema

MCP_PROTOCOL_VERSION = "2024-11-05"

TOOL_DEFINITIONS: list[dict[str, Any]] = [
    {
        "name": "autobio_run",
        "description": (
            "Run streaming FASTA/FASTQ QC, library forensics, 21-mer contamination screening "
            "(Mycoplasma, PhiX174, human rRNA, E. coli, UniVec), assay-aware verdict evaluation, "
            "and fastp/cutadapt fix command generation."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["input_file"],
            "properties": {
                "input_file": {"type": "string", "description": "Path to FASTA/FASTQ(.gz) file."},
                "assay": {
                    "type": "string",
                    "enum": list(SUPPORTED_ASSAYS),
                    "default": "auto",
                    "description": "Assay profile or 'auto' to infer from reads.",
                },
                "max_records": {
                    "type": "integer",
                    "minimum": 1,
                    "description": "Optional record cap for fast previews.",
                },
                "write_reports": {
                    "type": "boolean",
                    "default": False,
                    "description": "Write JSON/CSV/PDF/PNG artifacts to output_dir.",
                },
                "output_dir": {
                    "type": "string",
                    "description": "Directory for reports when write_reports is true.",
                },
            },
        },
    },
    {
        "name": "autobio_forensics",
        "description": (
            "Infer sequencing platform, 2-color vs 4-color chemistry, Phred encoding (+33/+64), "
            "adapter kit, read structure (e.g. 10x 28 bp barcode+UMI), bisulfite conversion, "
            "and likely assay directly from raw reads."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["input_file"],
            "properties": {
                "input_file": {"type": "string", "description": "Path to FASTA/FASTQ(.gz) file."},
                "max_records": {
                    "type": "integer",
                    "minimum": 1,
                    "default": 50000,
                    "description": "Number of reads to inspect (default 50,000).",
                },
            },
        },
    },
    {
        "name": "autobio_cohort",
        "description": (
            "Compare multiple FASTQ/FASTA files or saved AutoBioPipe JSON reports to flag "
            "outlier samples (robust MAD z-scores), lane/flowcell batch effects, and QC drift."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["inputs"],
            "properties": {
                "inputs": {
                    "type": "array",
                    "items": {"type": "string"},
                    "minItems": 1,
                    "description": "List of FASTQ/FASTA files or saved JSON report paths.",
                },
                "z_threshold": {
                    "type": "number",
                    "default": 3.5,
                    "description": "Robust z-score threshold for flagging outliers.",
                },
                "assay": {
                    "type": "string",
                    "enum": list(SUPPORTED_ASSAYS),
                    "default": "auto",
                },
            },
        },
    },
    {
        "name": "autobio_schema",
        "description": "Return the strict Draft 2020-12 JSON Schema for AutoBioPipe reports.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "kind": {
                    "type": "string",
                    "enum": ["report", "cohort"],
                    "default": "report",
                }
            },
        },
    },
]


def _call_tool(name: str, arguments: Mapping[str, Any]) -> dict[str, Any]:
    """Dispatch an MCP tools/call invocation and return structured JSON."""
    if name == "autobio_run":
        input_file = Path(str(arguments["input_file"]))
        assay = str(arguments.get("assay", "auto"))
        write_reports = bool(arguments.get("write_reports", False))
        output_dir = Path(str(arguments["output_dir"])) if arguments.get("output_dir") else None
        config = load_config()
        if arguments.get("max_records") is not None:
            config.pipeline.max_records = int(arguments["max_records"])
        result = run_pipeline(
            input_file=input_file,
            output_dir=output_dir,
            config=config,
            assay=assay,
            write_reports=write_reports,
            print_report=False,
        )
        return build_report_payload(
            result.detection,
            result.qc_result,
            result.decision,
            result.visualizations,
        )

    if name == "autobio_forensics":
        input_file = Path(str(arguments["input_file"]))
        max_records = int(arguments.get("max_records", 50_000))
        detection = detect_file(input_file)
        if detection.file_type == "unknown":
            raise ValueError(f"Unable to determine file type for '{input_file.name}'")
        stream = parse_file(input_file, detection.file_type, max_records=max_records)
        bundle = run_qc_streaming(stream, file_name=input_file.name, file_type=detection.file_type)
        forensics = analyze_forensics(bundle)
        return {
            "file_name": input_file.name,
            "file_type": detection.file_type,
            "records_inspected": bundle.qc_result.total_records,
            "forensics": _json_ready(forensics),
        }

    if name == "autobio_cohort":
        raw_inputs = arguments.get("inputs") or []
        paths = [Path(str(item)) for item in raw_inputs]
        z_threshold = float(arguments.get("z_threshold", 3.5))
        config = load_config()
        config.pipeline.assay = str(arguments.get("assay", "auto"))
        cohort_report = run_cohort(paths, config=config, z_threshold=z_threshold)
        return cohort_report.as_dict()

    if name == "autobio_schema":
        kind = str(arguments.get("kind", "report"))
        return get_schema(kind)

    raise KeyError(f"Unknown tool: {name}")


def handle_jsonrpc_request(request: Mapping[str, Any]) -> Optional[dict[str, Any]]:
    """Process one JSON-RPC 2.0 MCP message and return a response dict (or None for notifications)."""
    method = request.get("method")
    req_id = request.get("id")
    params = request.get("params") or {}

    # Notifications have no id and expect no reply
    if req_id is None and isinstance(method, str) and method.startswith("notifications/"):
        return None

    if method == "initialize":
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "result": {
                "protocolVersion": MCP_PROTOCOL_VERSION,
                "capabilities": {"tools": {}},
                "serverInfo": {
                    "name": "autobiopipe",
                    "version": __version__,
                },
            },
        }

    if method == "ping":
        return {"jsonrpc": "2.0", "id": req_id, "result": {}}

    if method == "tools/list":
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "result": {"tools": TOOL_DEFINITIONS},
        }

    if method == "tools/call":
        tool_name = str(params.get("name", ""))
        tool_args = params.get("arguments") or {}
        try:
            data = _call_tool(tool_name, tool_args)
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [
                        {
                            "type": "text",
                            "text": json.dumps(data, indent=2),
                        }
                    ],
                    "structuredContent": data,
                    "isError": False,
                },
            }
        except KeyError as exc:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "error": {"code": -32601, "message": str(exc)},
            }
        except Exception as exc:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "result": {
                    "content": [{"type": "text", "text": f"Error: {exc}"}],
                    "isError": True,
                },
            }

    return {
        "jsonrpc": "2.0",
        "id": req_id,
        "error": {"code": -32601, "message": f"Method not found: {method}"},
    }


def serve_stdio(
    stdin: Optional[TextIO] = None,
    stdout: Optional[TextIO] = None,
) -> None:
    """Run a newline-delimited JSON-RPC 2.0 MCP loop over stdio."""
    in_stream = stdin or sys.stdin
    out_stream = stdout or sys.stdout

    for raw_line in in_stream:
        line = raw_line.strip()
        if not line:
            continue
        try:
            message = json.loads(line)
        except json.JSONDecodeError as exc:
            response = {
                "jsonrpc": "2.0",
                "id": None,
                "error": {"code": -32700, "message": f"Parse error: {exc}"},
            }
            out_stream.write(json.dumps(response) + "\n")
            out_stream.flush()
            continue

        response = handle_jsonrpc_request(message)
        if response is not None:
            out_stream.write(json.dumps(response) + "\n")
            out_stream.flush()
