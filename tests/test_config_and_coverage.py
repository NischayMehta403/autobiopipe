"""Additional coverage tests for config validation, edge cases, forensics, rules, and CLI."""

from __future__ import annotations

import random
from pathlib import Path

import pytest
from typer.testing import CliRunner

from autobiopipe.biology import analyze_biology
from autobiopipe.cli import app
from autobiopipe.config import (
    AutoBioPipeConfig,
    BiologyConfig,
    PipelineConfig,
    QCConfig,
    VisualizationConfig,
    load_config,
)
from autobiopipe.decision import DecisionEngine, Severity
from autobiopipe.forensics import analyze_forensics
from autobiopipe.parser import FastaRecord, FastqRecord
from autobiopipe.pipeline import run_pipeline
from autobiopipe.qc import run_qc, run_qc_streaming
from autobiopipe.visualization import generate_visualizations

runner = CliRunner()


class TestConfigLoadingAndValidation:
    def test_loads_bundled_example_configs(self) -> None:
        repo_root = Path(__file__).resolve().parent.parent
        cfg = load_config(repo_root / "examples" / "config.toml")
        strict = load_config(repo_root / "examples" / "config_strict.toml")
        assert cfg.qc.min_avg_quality == 20.0
        assert strict.qc.min_avg_quality > cfg.qc.min_avg_quality

    def test_config_errors_for_missing_and_invalid_toml(self, tmp_path: Path) -> None:
        with pytest.raises(FileNotFoundError):
            load_config(tmp_path / "missing.toml")

        bad_toml = tmp_path / "bad.toml"
        bad_toml.write_text("[qc\nmin_avg_quality = 20\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Invalid TOML"):
            load_config(bad_toml)

        bad_section = tmp_path / "bad_section.toml"
        bad_section.write_text('qc = "not-a-table"\n', encoding="utf-8")
        with pytest.raises(ValueError, match="must be a table"):
            load_config(bad_section)

    def test_threshold_validators(self) -> None:
        with pytest.raises(ValueError):
            QCConfig(min_avg_quality=-1.0)
        with pytest.raises(ValueError):
            QCConfig(gc_content_min=80.0, gc_content_max=20.0)
        with pytest.raises(ValueError):
            QCConfig(min_read_length=0)
        with pytest.raises(ValueError):
            QCConfig(n_fraction_warning_threshold=0.5, n_fraction_critical_threshold=0.1)
        with pytest.raises(ValueError):
            QCConfig(small_dataset_threshold=0)
        with pytest.raises(ValueError):
            QCConfig(adapter_warning_threshold=0.5, adapter_critical_threshold=0.1)
        with pytest.raises(ValueError):
            QCConfig(poly_g_warning_threshold=0.5, poly_g_critical_threshold=0.1)
        with pytest.raises(ValueError):
            QCConfig(overrepresented_warning_threshold=0.5, overrepresented_critical_threshold=0.1)
        with pytest.raises(ValueError):
            BiologyConfig(gene_max_length=0)
        with pytest.raises(ValueError):
            BiologyConfig(gene_max_length=100, genome_min_length=50)
        with pytest.raises(ValueError):
            BiologyConfig(coding_score_coding_threshold=0.2, coding_score_noncoding_threshold=0.5)
        with pytest.raises(ValueError):
            BiologyConfig(homopolymer_run_threshold=1)
        with pytest.raises(ValueError):
            BiologyConfig(gc_extreme_low=90.0, gc_extreme_high=10.0)
        with pytest.raises(ValueError):
            BiologyConfig(gc_skew_warning_threshold=0.5, gc_skew_critical_threshold=0.2)
        with pytest.raises(ValueError):
            BiologyConfig(short_sequence_length_threshold=0)
        with pytest.raises(ValueError):
            BiologyConfig(short_read_max_length=0)
        with pytest.raises(ValueError):
            VisualizationConfig(dpi=30)
        with pytest.raises(ValueError):
            VisualizationConfig(histogram_bins=2)
        with pytest.raises(ValueError):
            PipelineConfig(max_records=0)
        with pytest.raises(ValueError):
            PipelineConfig(reservoir_size=0)


class TestForensicsAndDecisionEdges:
    def test_infers_wgs_and_continuous_quality(self) -> None:
        rng = random.Random(77)
        # Non-random biological-like GC (~42%) + continuous quality alphabet
        q_alphabet = "".join(chr(c) for c in range(45, 74))
        records = [
            FastqRecord(
                f"M00123:1:000-XYZ:1:1101:{i}:100",
                "1:N:0:ATCG",
                "".join(rng.choices("ACGT", weights=[0.29, 0.21, 0.21, 0.29], k=150)),
                "".join(rng.choices(q_alphabet, k=150)),
            )
            for i in range(120)
        ]
        bundle = run_qc_streaming(records, "wgs.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.inferred_assay == "wgs"
        assert forensics.quality_binning.startswith("continuous")
        assert forensics.chemistry == "4-color"

    def test_infers_long_read_and_bottom_bisulfite(self) -> None:
        rng = random.Random(88)
        long_recs = [
            FastqRecord(
                f"a1b2c3d4-1234-5678-9abc-def0123456{i:02d}",
                "runid=abc",
                "".join(rng.choices("ACGT", weights=[0.30, 0.20, 0.20, 0.30], k=1200 + (i * 50))),
                "?" * (1200 + (i * 50)),
            )
            for i in range(30)
        ]
        long_bundle = run_qc_streaming(long_recs, "ont.fastq", "fastq")
        long_f = analyze_forensics(long_bundle)
        assert long_f.inferred_assay == "long_read"
        assert long_f.read_structure == "long_read"

        # Bottom-strand bisulfite (G-depleted, A-rich)
        bs_recs = [
            FastqRecord(
                f"r{i}",
                "",
                "".join(rng.choices("ACGT", weights=[0.48, 0.24, 0.02, 0.26], k=100)),
                "I" * 100,
            )
            for i in range(60)
        ]
        bs_bundle = run_qc_streaming(bs_recs, "bs_r2.fastq", "fastq")
        bs_f = analyze_forensics(bs_bundle)
        assert bs_f.bisulfite_converted is True
        assert bs_f.bisulfite_strand == "bottom_g_depleted"
        bs_bundle.qc_result.biology = analyze_biology(bs_bundle.reservoir, BiologyConfig(), file_type="fastq")
        bs_bundle.qc_result.assay_used = "bisulfite"
        dec = DecisionEngine(AutoBioPipeConfig()).evaluate(bs_bundle.qc_result)
        assert any(f.rule_id == "QC015" and f.expected_for_assay for f in dec.findings)

    def test_adapter_polyg_and_overrep_rules_fire(self) -> None:
        truseq = "ACGTGCATGCATGCATGCATAGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
        polyg = "ACGTGCATGCATGCATGCAT" + ("G" * 25)
        recs = [FastqRecord(f"r{i}", "", truseq, "I" * len(truseq)) for i in range(60)]
        recs += [FastqRecord(f"g{i}", "", polyg, "I" * len(polyg)) for i in range(60)]
        qc = run_qc(recs, "dirty.fastq", "fastq")
        dec = DecisionEngine(AutoBioPipeConfig()).evaluate(qc)
        rule_ids = {f.rule_id for f in dec.findings}
        assert {"QC016", "QC017", "QC018"} <= rule_ids
        assert dec.overall_status == "FAIL"

    def test_fasta_placeholder_plot_and_forensics(self, fasta_file: Path, tmp_path: Path) -> None:
        result = run_pipeline(fasta_file, output_dir=tmp_path, print_report=False)
        assert result.visualizations is not None
        assert result.visualizations.quality_profile.exists()
        assert result.qc_result.forensics is not None
        assert result.qc_result.forensics.inferred_assay == "unknown"

        # Test visualization fallback when fine histograms are empty
        recs = [FastaRecord("s1", "", "ATGC"), FastaRecord("s2", "", "GGCC")]
        qc = run_qc(recs, "mem.fasta", "fasta")
        qc.gc_fine_histogram = {}
        qc.length_counts = {}
        arts = generate_visualizations(recs, qc, tmp_path / "vis", VisualizationConfig())
        assert arts.gc_distribution.exists()
        assert arts.length_distribution.exists()


class TestAdditionalCLICoverage:
    def test_forensics_human_readable_and_error(self, fastq_file: Path, tmp_path: Path) -> None:
        ok = runner.invoke(app, ["forensics", str(fastq_file)])
        assert ok.exit_code == 0
        assert "Inferred assay:" in ok.stdout

        err = runner.invoke(app, ["forensics", str(tmp_path / "nope.fastq")])
        assert err.exit_code == 1

    def test_schema_invalid_kind_and_run_errors(self, tmp_path: Path) -> None:
        bad_schema = runner.invoke(app, ["schema", "--kind", "bogus"])
        assert bad_schema.exit_code == 1

        bad_run = runner.invoke(app, ["run", str(tmp_path / "missing.fastq"), "--verbose"])
        assert bad_run.exit_code == 1

        bad_cohort = runner.invoke(app, ["cohort", str(tmp_path / "missing.fastq")])
        assert bad_cohort.exit_code == 1
