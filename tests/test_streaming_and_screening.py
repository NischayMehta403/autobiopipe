"""Tests for HyperLogLog, Phred detection, streaming QC, ORF bugfix, and sequence screening."""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from autobiopipe.biology import analyze_biology, estimate_coding_potential
from autobiopipe.config import AutoBioPipeConfig, BiologyConfig
from autobiopipe.decision import DecisionEngine
from autobiopipe.hll import HyperLogLog
from autobiopipe.parser import (
    FastaRecord,
    FastqRecord,
    detect_phred_encoding,
    detect_phred_encoding_from_bounds,
)
from autobiopipe.qc import StreamingQCAccumulator, run_qc, run_qc_streaming
from autobiopipe.screening import screen_sequences


class TestHyperLogLog:
    def test_exact_on_small_dataset(self) -> None:
        hll = HyperLogLog(precision=10, exact_limit=500)
        for i in range(100):
            hll.add(f"SEQ_{i % 25}")
        assert hll.estimate_cardinality() == 25
        assert hll.duplicate_fraction() == pytest.approx(0.75)

    def test_transitions_to_hll_on_large_cardinality(self) -> None:
        hll = HyperLogLog(precision=12, exact_limit=100)
        for i in range(12_000):
            hll.add(f"READ_{i:06d}_ACGT")
        est = hll.estimate_cardinality()
        assert 11_000 <= est <= 13_000
        assert hll.duplicate_fraction() < 0.08

    def test_empty_hll(self) -> None:
        hll = HyperLogLog()
        assert hll.estimate_cardinality() == 0
        assert hll.duplicate_fraction() == 0.0

    def test_invalid_parameters_raise(self) -> None:
        with pytest.raises(ValueError, match="precision"):
            HyperLogLog(precision=2)
        with pytest.raises(ValueError, match="exact_limit"):
            HyperLogLog(exact_limit=-1)


class TestPhredEncoding:
    def test_detects_phred33(self) -> None:
        enc = detect_phred_encoding(["!#$%IIII"])
        assert enc.encoding == "Phred+33"
        assert enc.offset == 33
        assert enc.confidence == "high"

    def test_detects_phred64(self) -> None:
        enc = detect_phred_encoding(["hhhhhhhh", "bbbbbbbb"])
        assert enc.encoding == "Phred+64"
        assert enc.offset == 64
        assert enc.confidence == "high"

    def test_detects_solexa64(self) -> None:
        enc = detect_phred_encoding([";<=>hhhh"])
        assert enc.encoding == "Solexa+64"
        assert enc.offset == 64

    def test_ambiguous_range_defaults_to_phred33(self) -> None:
        enc = detect_phred_encoding(["BBBBIIII"])
        assert enc.encoding == "Phred+33"
        assert enc.confidence == "ambiguous"

    def test_empty_qualities(self) -> None:
        enc = detect_phred_encoding([])
        assert enc.encoding == "unknown"
        assert detect_phred_encoding_from_bounds(0, 0).offset == 33

    def test_streaming_qc_auto_decodes_phred64(self) -> None:
        # ASCII 'h' is 104 -> Phred+64 score = 40
        records = [FastqRecord(f"r{i}", "", "ATGCATGCATGCATGC", "h" * 16) for i in range(50)]
        bundle = run_qc_streaming(records, "legacy.fastq", "fastq")
        assert bundle.qc_result.quality is not None
        assert bundle.qc_result.quality.phred_encoding == "Phred+64"
        assert bundle.qc_result.quality.phred_offset == 64
        assert bundle.qc_result.quality.mean_per_read == pytest.approx(40.0)


class TestStreamingReservoir:
    def test_reservoir_caps_memory_while_counting_all_reads(self) -> None:
        acc = StreamingQCAccumulator("big.fastq", "fastq", reservoir_size=40)
        for i in range(500):
            acc.update(FastqRecord(f"r{i}", "", "ATGC" * 10, "I" * 40))
        bundle = acc.finalize()
        assert bundle.qc_result.total_records == 500
        assert len(bundle.reservoir) == 40
        assert bundle.qc_result.length.median == pytest.approx(40.0)


class TestScreeningAndNoise:
    def test_detects_truseq_adapter_and_poly_g(self) -> None:
        truseq_read = "ACGTACGTACGTACGTACGTAGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
        polyg_read = "ACGTACGTACGTACGTACGTGGGGGGGGGGGGGGGGGG"
        records = [FastqRecord(f"a{i}", "", truseq_read, "I" * len(truseq_read)) for i in range(60)]
        records += [FastqRecord(f"g{i}", "", polyg_read, "I" * len(polyg_read)) for i in range(60)]
        summary = screen_sequences(records)
        assert summary.dominant_adapter_kit == "truseq"
        assert summary.adapter_fraction == pytest.approx(0.5)
        assert summary.poly_g_fraction == pytest.approx(0.5)
        assert summary.overrepresented_sequences

    def test_uniform_random_noise_is_flagged_and_fails_decision(self) -> None:
        rng = random.Random(123)
        records = [
            FastqRecord(f"r{i}", "", "".join(rng.choices("ACGT", k=150)), "I" * 150)
            for i in range(300)
        ]
        qc_result = run_qc(records, "random.fastq", "fastq")
        assert qc_result.screening is not None
        assert qc_result.screening.is_likely_random_noise is True
        assert qc_result.screening.random_sequence_score >= 0.85

        decision = DecisionEngine(AutoBioPipeConfig()).evaluate(qc_result)
        assert decision.overall_status == "FAIL"
        assert any(f.rule_id == "QC020" for f in decision.findings)


class TestORFBugfixAndShortReadGating:
    def test_orf_codon_bias_uses_actual_orf_coordinates(self) -> None:
        # 12-base homopolymer prefix before the actual ORF
        prefix = "CCCCCCCCCCCC"
        orf = "ATGAAAGGGCCCTTTTAA"
        result_with_prefix = estimate_coding_potential(prefix + orf, BiologyConfig())
        result_orf_only = estimate_coding_potential(orf, BiologyConfig())
        assert result_with_prefix.longest_orf_start == len(prefix)
        assert result_with_prefix.longest_orf_end == len(prefix) + len(orf)
        assert result_with_prefix.longest_orf_nt == len(orf)
        assert result_with_prefix.codon_usage_bias == pytest.approx(result_orf_only.codon_usage_bias)

    def test_short_read_fastq_disables_orf_and_coding_rules(self) -> None:
        records = [
            FastqRecord(f"r{i}", "", "ACGTACGTACGTACGT" * 9 + "ACGTAC", "I" * 150)
            for i in range(120)
        ]
        bio = analyze_biology(records, BiologyConfig(), file_type="fastq")
        assert bio.sequence_scale == "short_read"
        assert bio.inferred_organism_type == "short_read_library"
        assert bio.coding_applicable is False
        assert bio.coding_potential_classification == "not_applicable"

        qc_result = run_qc(records, "short.fastq", "fastq")
        qc_result.biology = bio
        decision = DecisionEngine(AutoBioPipeConfig()).evaluate(qc_result)
        assert all(f.rule_id not in {"QC011", "QC012"} for f in decision.findings)
