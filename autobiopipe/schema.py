"""Strict JSON Schema definitions and validation for AutoBioPipe outputs."""

from __future__ import annotations

from typing import Any, Mapping

REPORT_JSON_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "$id": "https://github.com/NischayMehta403/autobiopipe/schemas/report-v2.json",
    "title": "AutoBioPipe QC Report",
    "type": "object",
    "additionalProperties": False,
    "required": [
        "schema_version",
        "autobiopipe_version",
        "generated_at",
        "detection",
        "qc",
        "decision",
        "visualizations",
    ],
    "properties": {
        "schema_version": {"type": "string", "const": "2.0"},
        "autobiopipe_version": {"type": "string"},
        "generated_at": {"type": "string"},
        "detection": {
            "type": "object",
            "required": [
                "file_path",
                "file_type",
                "is_compressed",
                "sequencing_type",
                "detection_method",
                "confidence",
                "warnings",
            ],
            "properties": {
                "file_path": {"type": "string"},
                "file_type": {"type": "string", "enum": ["fasta", "fastq", "unknown"]},
                "is_compressed": {"type": "boolean"},
                "sequencing_type": {"type": "string", "enum": ["single-end", "paired-end"]},
                "paired_mate": {"type": ["string", "null"]},
                "detection_method": {"type": "string"},
                "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
                "warnings": {"type": "array", "items": {"type": "string"}},
            },
        },
        "qc": {
            "type": "object",
            "required": [
                "file_name",
                "file_type",
                "total_records",
                "gc",
                "length",
                "quality",
                "n_fraction",
                "duplicate_fraction",
                "estimated_unique_records",
                "assay_used",
            ],
            "properties": {
                "file_name": {"type": "string"},
                "file_type": {"type": "string"},
                "total_records": {"type": "integer", "minimum": 0},
                "n_fraction": {"type": "number", "minimum": 0.0, "maximum": 1.0},
                "duplicate_fraction": {"type": "number", "minimum": 0.0, "maximum": 1.0},
                "estimated_unique_records": {"type": "integer", "minimum": 0},
                "sequence_scale": {"type": "string"},
                "assay_used": {"type": "string"},
                "gc": {
                    "type": "object",
                    "required": ["mean", "std_dev", "min_value", "max_value", "histogram"],
                },
                "length": {
                    "type": "object",
                    "required": [
                        "mean",
                        "std_dev",
                        "min_value",
                        "max_value",
                        "median",
                        "coefficient_of_variation",
                        "total_bases",
                    ],
                },
                "quality": {"type": ["object", "null"]},
                "screening": {"type": ["object", "null"]},
                "biology": {"type": ["object", "null"]},
                "forensics": {"type": ["object", "null"]},
                "contamination": {"type": ["object", "null"]},
                "warnings": {"type": "array", "items": {"type": "string"}},
            },
        },
        "decision": {
            "type": "object",
            "required": [
                "overall_status",
                "summary",
                "total_score",
                "assay_profile",
                "assay_display_name",
                "findings",
                "fix_commands",
            ],
            "properties": {
                "overall_status": {"type": "string", "enum": ["PASS", "WARNING", "FAIL"]},
                "summary": {"type": "string"},
                "total_score": {"type": "integer", "minimum": 0},
                "assay_profile": {"type": "string"},
                "assay_display_name": {"type": "string"},
                "findings": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "required": [
                            "rule_id",
                            "severity",
                            "metric",
                            "message",
                            "recommendation",
                            "expected_for_assay",
                        ],
                        "properties": {
                            "rule_id": {"type": "string"},
                            "severity": {"type": "string", "enum": ["INFO", "WARNING", "CRITICAL"]},
                            "metric": {"type": "string"},
                            "message": {"type": "string"},
                            "recommendation": {"type": "string"},
                            "value": {"type": ["number", "null"]},
                            "threshold": {"type": ["number", "null"]},
                            "possible_cause": {"type": "string"},
                            "next_step": {"type": "string"},
                            "validation_method": {"type": "string"},
                            "expected_for_assay": {"type": "boolean"},
                        },
                    },
                },
                "fix_commands": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "required": ["tool", "reason", "command"],
                        "properties": {
                            "tool": {"type": "string"},
                            "reason": {"type": "string"},
                            "command": {"type": "string"},
                        },
                    },
                },
            },
        },
        "visualizations": {
            "type": ["object", "null"],
            "properties": {
                "gc_distribution": {"type": "string"},
                "length_distribution": {"type": "string"},
                "quality_profile": {"type": "string"},
            },
        },
    },
}


COHORT_JSON_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "$id": "https://github.com/NischayMehta403/autobiopipe/schemas/cohort-v2.json",
    "title": "AutoBioPipe Cohort QC Report",
    "type": "object",
    "additionalProperties": False,
    "required": [
        "schema_version",
        "autobiopipe_version",
        "sample_count",
        "z_threshold",
        "summary",
        "outlier_samples",
        "cohort_medians",
        "batch_effects",
        "drift_alerts",
        "samples",
    ],
    "properties": {
        "schema_version": {"type": "string", "const": "2.0"},
        "autobiopipe_version": {"type": "string"},
        "sample_count": {"type": "integer", "minimum": 0},
        "z_threshold": {"type": "number", "minimum": 0.0},
        "summary": {"type": "string"},
        "outlier_samples": {"type": "array", "items": {"type": "string"}},
        "cohort_medians": {"type": "object"},
        "batch_effects": {"type": "array", "items": {"type": "object"}},
        "drift_alerts": {"type": "array", "items": {"type": "object"}},
        "samples": {"type": "array", "items": {"type": "object"}},
    },
}


def get_schema(kind: str = "report") -> dict[str, Any]:
    """Return the strict JSON Schema for ``report`` or ``cohort`` payloads."""
    normalized = kind.strip().lower()
    if normalized == "report":
        return REPORT_JSON_SCHEMA
    if normalized == "cohort":
        return COHORT_JSON_SCHEMA
    raise ValueError(f"Unknown schema kind '{kind}'. Expected 'report' or 'cohort'.")


def validate_report_payload(payload: Mapping[str, Any]) -> list[str]:
    """Validate a single-sample JSON payload against the strict v2 contract.

    Returns a list of validation error strings (empty when valid).
    """
    errors: list[str] = []
    if payload.get("schema_version") != "2.0":
        errors.append("schema_version must be '2.0'")
    for key in REPORT_JSON_SCHEMA["required"]:
        if key not in payload:
            errors.append(f"Missing required top-level field: {key}")

    decision = payload.get("decision")
    if isinstance(decision, Mapping):
        if decision.get("overall_status") not in {"PASS", "WARNING", "FAIL"}:
            errors.append("decision.overall_status must be PASS, WARNING, or FAIL")
        if not isinstance(decision.get("findings"), list):
            errors.append("decision.findings must be a list")
        if not isinstance(decision.get("fix_commands"), list):
            errors.append("decision.fix_commands must be a list")
    else:
        errors.append("decision must be an object")

    qc = payload.get("qc")
    if isinstance(qc, Mapping):
        for field_name in ("total_records", "gc", "length", "n_fraction", "duplicate_fraction"):
            if field_name not in qc:
                errors.append(f"Missing required qc field: {field_name}")
    else:
        errors.append("qc must be an object")

    return errors
