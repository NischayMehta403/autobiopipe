"""Tests for cohort outlier detection, batch effects, drift, JSON schema, MCP server, and CLI."""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from autobiopipe.cli import app
from autobiopipe.mcp_server import handle_jsonrpc_request, serve_stdio
from autobiopipe.ml.cohort import (
    SampleCohortEntry,
    analyze_cohort_entries,
    compute_robust_z_scores,
    print_cohort_report,
    run_cohort,
    write_cohort_csv,
    write_cohort_json,
)
from autobiopipe.pipeline import run_pipeline
from autobiopipe.schema import get_schema, validate_report_payload

runner = CliRunner()


class TestCohortAnalysis:
    def test_robust_z_scores_handle_zero_mad_cleanly(self) -> None:
        med, zs = compute_robust_z_scores([0.0, 0.0, 0.0, 0.0, 0.0, 0.35], metric_name="poly_g_fraction")
        assert med == 0.0
        assert zs[-1] > 3.5

    def test_flags_outlier_sample_and_batch_effects_and_drift(self) -> None:
        entries = [
            SampleCohortEntry(
                sample_name=f"s{i}",
                file_path=f"/tmp/s{i}.fq",
                overall_status="PASS",
                inferred_assay="rnaseq",
                assay_used="rnaseq",
                flowcell_id="FC_A" if i < 3 else "FC_B",
                lane=1 if i < 3 else 2,
                run_number=i + 1,
                metrics={
                    "mean_quality": 38.0 - (i * 2.5),
                    "gc_mean": 48.0 + (0.2 if i < 5 else 25.0),
                    "poly_g_fraction": 0.01 if i < 3 else 0.12,
                },
            )
            for i in range(6)
        ]
        report = analyze_cohort_entries(entries, z_threshold=3.5)
        assert "s5" in report.outlier_samples
        assert any(b.group_by == "flowcell" and b.metric == "poly_g_fraction" for b in report.batch_effects)
        assert any(d.metric == "mean_quality" and d.direction == "decreasing" for d in report.drift_alerts)

    def test_cohort_runs_on_fastq_and_saved_json_and_writes_outputs(self, tmp_path: Path) -> None:
        paths = []
        for idx in range(5):
            fq = tmp_path / f"sample_{idx}.fastq"
            qual = "I" * 60 if idx < 4 else "#" * 60
            seq = "ACGTGCATGCAT" * 5 if idx < 4 else "GGGGGGGGGG" * 6
            fq.write_text("".join(f"@A001:{idx+1}:FC1:1:1:1:{r} 1:N:0:AA\n{seq}\n+\n{qual}\n" for r in range(30)), encoding="utf-8")
            paths.append(fq)

        report = run_cohort(paths)
        assert report.sample_count == 5
        assert "sample_4.fastq" in report.outlier_samples

        out_json = write_cohort_json(report, tmp_path / "cohort.json")
        out_csv = write_cohort_csv(report, tmp_path / "cohort.csv")
        assert out_json.exists()
        assert out_csv.exists()
        print_cohort_report(report)

        # Also test loading from saved per-sample JSON reports
        json_paths = []
        for fq in paths[:3]:
            res = run_pipeline(fq, output_dir=tmp_path / f"out_{fq.stem}", print_report=False)
            assert res.output_json is not None
            json_paths.append(res.output_json)
        json_cohort = run_cohort(json_paths)
        assert json_cohort.sample_count == 3


class TestSchemaAndMCP:
    def test_pipeline_json_matches_strict_v2_schema(self, fastq_file: Path, tmp_path: Path) -> None:
        result = run_pipeline(fastq_file, output_dir=tmp_path, print_report=False)
        assert result.output_json is not None
        payload = json.loads(result.output_json.read_text(encoding="utf-8"))
        assert validate_report_payload(payload) == []
        assert get_schema("report")["title"] == "AutoBioPipe QC Report"
        assert get_schema("cohort")["title"] == "AutoBioPipe Cohort QC Report"
        with pytest.raises(ValueError, match="Unknown schema kind"):
            get_schema("invalid")

    def test_validate_report_payload_detects_missing_fields(self) -> None:
        errors = validate_report_payload({"schema_version": "1.0"})
        assert errors

    def test_mcp_stdio_roundtrip(self, fastq_file: Path) -> None:
        requests = [
            {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
            {"jsonrpc": "2.0", "method": "notifications/initialized"},
            {"jsonrpc": "2.0", "id": 2, "method": "ping"},
            {"jsonrpc": "2.0", "id": 3, "method": "tools/list"},
            {
                "jsonrpc": "2.0",
                "id": 4,
                "method": "tools/call",
                "params": {"name": "autobio_schema", "arguments": {"kind": "report"}},
            },
            {
                "jsonrpc": "2.0",
                "id": 5,
                "method": "tools/call",
                "params": {"name": "autobio_forensics", "arguments": {"input_file": str(fastq_file)}},
            },
            {
                "jsonrpc": "2.0",
                "id": 6,
                "method": "tools/call",
                "params": {
                    "name": "autobio_run",
                    "arguments": {"input_file": str(fastq_file), "assay": "generic", "write_reports": False},
                },
            },
            {
                "jsonrpc": "2.0",
                "id": 7,
                "method": "tools/call",
                "params": {"name": "autobio_cohort", "arguments": {"inputs": [str(fastq_file)]}},
            },
            {"jsonrpc": "2.0", "id": 8, "method": "unknown/method"},
        ]
        stdin_buf = io.StringIO("\n".join(json.dumps(r) for r in requests) + "\n{bad json\n")
        stdout_buf = io.StringIO()
        serve_stdio(stdin=stdin_buf, stdout=stdout_buf)

        responses = [json.loads(line) for line in stdout_buf.getvalue().splitlines() if line.strip()]
        # 8 requests with ids + 1 parse error (notification emits nothing)
        assert len(responses) == 9
        assert responses[0]["result"]["serverInfo"]["name"] == "autobiopipe"
        assert len(responses[2]["result"]["tools"]) == 4
        assert responses[3]["result"]["isError"] is False
        assert responses[5]["result"]["structuredContent"]["schema_version"] == "2.0"
        assert responses[7]["error"]["code"] == -32601
        assert responses[8]["error"]["code"] == -32700

    def test_mcp_unknown_tool_returns_error(self) -> None:
        resp = handle_jsonrpc_request(
            {"jsonrpc": "2.0", "id": 99, "method": "tools/call", "params": {"name": "nope", "arguments": {}}}
        )
        assert resp is not None
        assert resp["error"]["code"] == -32601


class TestNewCLICommands:
    def test_forensics_cli_json(self, fastq_file: Path) -> None:
        res = runner.invoke(app, ["forensics", str(fastq_file), "--json"])
        assert res.exit_code == 0
        data = json.loads(res.stdout)
        assert "phred_encoding" in data

    def test_schema_cli(self) -> None:
        res = runner.invoke(app, ["schema", "--kind", "cohort"])
        assert res.exit_code == 0
        assert "Cohort" in res.stdout

    def test_cohort_cli_exits_2_when_outlier_found(self, tmp_path: Path) -> None:
        paths = []
        for i in range(5):
            fq = tmp_path / f"s{i}.fastq"
            q = "I" * 40 if i < 4 else "!" * 40
            fq.write_text("".join(f"@r{j}\n{'ACGT' * 10}\n+\n{q}\n" for j in range(10)), encoding="utf-8")
            paths.append(str(fq))
        out_dir = tmp_path / "cohort_out"
        res = runner.invoke(app, ["cohort", *paths, "--output-dir", str(out_dir)])
        assert res.exit_code == 2
        assert (out_dir / "cohort_report.json").exists()
        assert (out_dir / "cohort_report.csv").exists()
