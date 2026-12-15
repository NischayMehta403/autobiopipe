"""Tests for library forensics, assay profiles, assay-aware verdicts, and fix commands."""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from autobiopipe.assays import ASSAY_PROFILES, resolve_assay_profile
from autobiopipe.config import AutoBioPipeConfig
from autobiopipe.decision import DecisionEngine, Severity
from autobiopipe.detect import detect_file
from autobiopipe.forensics import analyze_forensics, parse_read_headers
from autobiopipe.parser import FastqRecord
from autobiopipe.qc import run_qc_streaming
from autobiopipe.remediation import generate_fix_commands


def _realistic_base_seq(rng: random.Random, length: int, weights: tuple[float, float, float, float]) -> str:
    return "".join(rng.choices("ACGT", weights=weights, k=length))


class TestHeaderParsing:
    def test_parses_novaseq_casava_headers(self) -> None:
        hdrs = [
            "A00456:123:HFC99DSX2:2:1101:1234:5678 1:N:0:ATCACG",
            "A00456:123:HFC99DSX2:2:1101:1235:5679 1:N:0:ATCACG",
        ]
        meta = parse_read_headers(hdrs)
        assert meta.platform_hint == "Illumina NovaSeq 6000"
        assert meta.chemistry_hint == "2-color"
        assert meta.flowcell_ids == ["HFC99DSX2"]
        assert meta.lanes == [2]
        assert meta.run_numbers == [123]
        assert meta.read_number == 1

    def test_parses_sra_embedded_illumina_header(self) -> None:
        hdrs = ["SRR1234567.1 LH00123:12:223344LT3:1:1101:100:200 2:N:0:GGAA"]
        meta = parse_read_headers(hdrs)
        assert meta.is_sra_header is True
        assert meta.platform_hint == "Illumina NovaSeq X"
        assert meta.read_number == 2

    def test_parses_ont_and_pacbio_headers(self) -> None:
        ont = parse_read_headers(["a1b2c3d4-1234-5678-9abc-def012345678 runid=abc ch=12"])
        assert ont.platform_hint == "Oxford Nanopore"
        assert ont.chemistry_hint == "long-read"

        pb = parse_read_headers(["m64011_210101_120000/12345/ccs"])
        assert pb.platform_hint == "PacBio"
        assert pb.chemistry_hint == "long-read"


class TestForensicsInference:
    def test_infers_10x_scrna_from_28bp_r1(self) -> None:
        rng = random.Random(10)
        # 28 bp uniform Read 1 (16 bp barcode + 12 bp UMI) with NovaSeq 4-bin qualities
        quals = "".join(rng.choices("#:FF", weights=[1, 3, 20, 76], k=28))
        barcodes = [_realistic_base_seq(rng, 16, (0.3, 0.2, 0.2, 0.3)) for _ in range(15)]
        records = [
            FastqRecord(
                f"A00123:10:HFC1:1:1101:{i}:100",
                "1:N:0:ACTG",
                barcodes[i % 15] + _realistic_base_seq(rng, 12, (0.28, 0.22, 0.22, 0.28)),
                quals,
            )
            for i in range(150)
        ]
        bundle = run_qc_streaming(records, "pbmc_R1.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.read_structure == "10x_barcode_umi_r1"
        assert forensics.inferred_assay == "scrna"
        assert forensics.quality_binning.startswith("4-bin")
        assert forensics.chemistry == "2-color"

    def test_infers_bisulfite_from_c_depletion(self) -> None:
        rng = random.Random(20)
        # Unmethylated C -> T conversion: ~2% C, ~48% T
        records = [
            FastqRecord(
                f"r{i}",
                "",
                _realistic_base_seq(rng, 100, (0.26, 0.02, 0.24, 0.48)),
                "I" * 100,
            )
            for i in range(120)
        ]
        bundle = run_qc_streaming(records, "wgbs.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.bisulfite_converted is True
        assert forensics.bisulfite_strand == "top_c_depleted"
        assert forensics.inferred_assay == "bisulfite"

        # Bisulfite assay profile should not fail GC/GC-skew rules
        bundle.qc_result.forensics = forensics
        bundle.qc_result.assay_used = "bisulfite"
        decision = DecisionEngine(AutoBioPipeConfig()).evaluate(bundle.qc_result)
        assert all(f.rule_id != "QC006" or f.expected_for_assay for f in decision.findings)

    def test_infers_amplicon_from_fixed_5prime_primer(self) -> None:
        rng = random.Random(30)
        primer = "GTGYCAGCMGCCGCGGTAA".replace("Y", "C").replace("M", "A")
        amplicons = [primer + _realistic_base_seq(rng, 180, (0.28, 0.22, 0.26, 0.24)) for _ in range(10)]
        records = [
            FastqRecord(f"M00123:5:000000000-ABC:1:1101:{i}:100", "1:N:0:1", amplicons[i % 10], "I" * len(amplicons[0]))
            for i in range(150)
        ]
        bundle = run_qc_streaming(records, "16s.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.inferred_assay == "amplicon"
        assert forensics.five_prime_primer_entropy < 0.2

    def test_infers_atac_from_nextera_adapter(self) -> None:
        rng = random.Random(40)
        nextera = "CTGTCTCTTATACACATCT"
        records = []
        for i in range(150):
            body = _realistic_base_seq(rng, 81, (0.31, 0.19, 0.19, 0.31))
            seq = body + nextera if i < 60 else _realistic_base_seq(rng, 100, (0.31, 0.19, 0.19, 0.31))
            records.append(FastqRecord(f"r{i}", "", seq, "I" * len(seq)))
        bundle = run_qc_streaming(records, "atac.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.adapter_kit == "nextera"
        assert forensics.inferred_assay == "atac"

    def test_infers_small_rna_and_generates_cutadapt_command(self, tmp_path: Path) -> None:
        rng = random.Random(50)
        adapter = "TGGAATTCTCGGGTGCCAAGG"
        mirnas = [_realistic_base_seq(rng, 22, (0.30, 0.20, 0.28, 0.22)) for _ in range(12)]
        fq = tmp_path / "mirna.fastq"
        lines = []
        for i in range(150):
            seq = mirnas[i % 12] + adapter
            lines.append(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
        fq.write_text("".join(lines), encoding="utf-8")

        detection = detect_file(fq)
        bundle = run_qc_streaming(
            [FastqRecord(f"r{i}", "", mirnas[i % 12] + adapter, "I" * (22 + len(adapter))) for i in range(150)],
            fq.name,
            "fastq",
        )
        forensics = analyze_forensics(bundle)
        assert forensics.inferred_assay == "small_rna"

        profile = resolve_assay_profile("auto", forensics.inferred_assay)
        cmds = generate_fix_commands(detection, bundle.qc_result, profile)
        assert any(cmd.tool == "cutadapt" and adapter in cmd.command and "-m 18 -M 35" in cmd.command for cmd in cmds)

    def test_rnaseq_60pct_duplication_gets_expected_info_not_fail(self) -> None:
        rng = random.Random(60)
        # 5' random-hexamer bias in first 12 bases + 60% duplication (160 unique across 400 reads)
        pool = []
        for _ in range(160):
            head = _realistic_base_seq(rng, 12, (0.42, 0.14, 0.14, 0.30))
            tail = _realistic_base_seq(rng, 88, (0.24, 0.26, 0.26, 0.24))
            pool.append(head + tail)
        records = [FastqRecord(f"r{i}", "", pool[i % 160], "I" * 100) for i in range(400)]
        bundle = run_qc_streaming(records, "rnaseq.fastq", "fastq")
        forensics = analyze_forensics(bundle)
        assert forensics.inferred_assay == "rnaseq"
        assert 0.55 <= bundle.qc_result.duplicate_fraction <= 0.65

        bundle.qc_result.forensics = forensics
        bundle.qc_result.assay_used = "rnaseq"
        decision = DecisionEngine(AutoBioPipeConfig()).evaluate(bundle.qc_result)
        dup_findings = [f for f in decision.findings if f.rule_id == "QC014"]
        assert len(dup_findings) == 1
        assert dup_findings[0].severity == Severity.INFO
        assert dup_findings[0].expected_for_assay is True
        assert decision.overall_status == "PASS"

    def test_fix_command_includes_paired_mate_phred64_polyg_and_tail_trim(self, tmp_path: Path) -> None:
        r1 = tmp_path / "sample_R1.fastq"
        r2 = tmp_path / "sample_R2.fastq"
        r1.write_text("@r1\nATGC\n+\nhhhh\n", encoding="utf-8")
        r2.write_text("@r1\nATGC\n+\nhhhh\n", encoding="utf-8")
        detection = detect_file(r1)

        # Phred+64 qualities dropping to Q2 ('B' = 66) in last 10 bases + poly-G + TruSeq
        qual = ("h" * 90) + ("B" * 10)
        seq_adapter = ("ACGTGCATGC" * 6) + "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" + "AAAAAAA"
        seq_polyg = ("ACGTGCATGC" * 8) + ("G" * 20)
        records = [FastqRecord(f"a{i}", "", seq_adapter[:100], qual) for i in range(40)]
        records += [FastqRecord(f"g{i}", "", seq_polyg, qual) for i in range(40)]
        bundle = run_qc_streaming(records, r1.name, "fastq")
        bundle.qc_result.forensics = analyze_forensics(bundle)

        cmds = generate_fix_commands(detection, bundle.qc_result, ASSAY_PROFILES["rnaseq"])
        fastp_cmd = next(cmd for cmd in cmds if cmd.tool == "fastp")
        assert "-I sample_R2.fastq" in fastp_cmd.command
        assert "--phred64" in fastp_cmd.command
        assert "--trim_poly_g" in fastp_cmd.command
        assert "--adapter_sequence" in fastp_cmd.command
        assert "--trim_tail1 10" in fastp_cmd.command

    def test_invalid_assay_raises(self) -> None:
        with pytest.raises(ValueError, match="Unsupported assay"):
            resolve_assay_profile("nonexistent_assay")
