"""Tests for canonical 21-mer contamination screening sketches."""

from __future__ import annotations

import random

from autobiopipe.config import AutoBioPipeConfig
from autobiopipe.contamination import (
    KMER_SIZE,
    decode_kmer_set,
    encode_kmer_set,
    iter_canonical_kmers,
    load_sketches,
    screen_contamination,
)
from autobiopipe.decision import DecisionEngine, Severity
from autobiopipe.parser import FastqRecord
from autobiopipe.qc import run_qc


def _kmer_int_to_seq(kmer: int, k: int = KMER_SIZE) -> str:
    bases = "ACGT"
    chars = []
    for _ in range(k):
        chars.append(bases[kmer & 3])
        kmer >>= 2
    return "".join(reversed(chars))


def test_kmer_encoding_roundtrip_and_canonical_symmetry() -> None:
    seq = "ACGTACGTACGTACGTACGTA"
    revcomp = "TACGTACGTACGTACGTACGT"
    fwd_kmers = list(iter_canonical_kmers(seq, k=21))
    rc_kmers = list(iter_canonical_kmers(revcomp, k=21))
    assert fwd_kmers == rc_kmers
    assert len(fwd_kmers) == 1

    encoded = encode_kmer_set(fwd_kmers)
    assert decode_kmer_set(encoded) == frozenset(fwd_kmers)


def test_bundled_sketches_cover_five_targets() -> None:
    k, targets = load_sketches()
    assert k == 21
    keys = {t.key for t in targets}
    assert keys == {"mycoplasma", "phix174", "human_rrna", "ecoli", "univec"}
    for target in targets:
        assert len(target.kmers) > 1000


def test_detects_mycoplasma_and_flags_qc019() -> None:
    _, targets = load_sketches()
    myco = next(t for t in targets if t.key == "mycoplasma")
    myco_kmers = list(myco.kmers)[:10]

    rng = random.Random(99)
    records = []
    for i in range(100):
        if i < 10:
            seq = _kmer_int_to_seq(myco_kmers[i % len(myco_kmers)]) + "ACGTACGTACGT" * 5
        else:
            seq = "".join(rng.choices("ACGT", weights=[0.35, 0.15, 0.15, 0.35], k=81))
        records.append(FastqRecord(f"r{i}", "", seq, "I" * len(seq)))

    summary = screen_contamination(records)
    myco_hit = next(h for h in summary.targets if h.target == "mycoplasma")
    assert myco_hit.status == "high"
    assert myco_hit.matched_reads == 10
    assert "mycoplasma" in summary.detected_targets

    qc_result = run_qc(records, "cellline.fastq", "fastq")
    qc_result.contamination = summary
    decision = DecisionEngine(AutoBioPipeConfig()).evaluate(qc_result)
    assert any(f.rule_id == "QC019" and f.severity == Severity.CRITICAL for f in decision.findings)


def test_phix_spikein_trace_is_informational() -> None:
    _, targets = load_sketches()
    phix = next(t for t in targets if t.key == "phix174")
    phix_kmers = list(phix.kmers)[:3]

    rng = random.Random(101)
    records = []
    for i in range(200):
        if i < 2:
            seq = _kmer_int_to_seq(phix_kmers[i]) + "ACGTGCATGC" * 5
        else:
            seq = "".join(rng.choices("ACGT", weights=[0.35, 0.15, 0.15, 0.35], k=71))
        records.append(FastqRecord(f"r{i}", "", seq, "I" * len(seq)))

    summary = screen_contamination(records)
    phix_hit = next(h for h in summary.targets if h.target == "phix174")
    assert phix_hit.status == "detected"

    qc_result = run_qc(records, "lane1.fastq", "fastq")
    qc_result.contamination = summary
    decision = DecisionEngine(AutoBioPipeConfig()).evaluate(qc_result)
    phix_findings = [f for f in decision.findings if f.metric == "contamination_phix174"]
    assert len(phix_findings) == 1
    assert phix_findings[0].severity == Severity.INFO
    assert phix_findings[0].expected_for_assay is True
