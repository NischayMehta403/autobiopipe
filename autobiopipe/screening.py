"""Sequence screening for adapters, poly-G tails, overrepresented reads, and synthetic noise."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from typing import Optional, Sequence

from autobiopipe.parser import AnyRecord

ADAPTER_KITS: dict[str, tuple[str, tuple[str, ...]]] = {
    "truseq": (
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        ("AGATCGGAAGAGC", "GATCGGAAGAGCA", "GATCGGAAGAGCG"),
    ),
    "nextera": (
        "CTGTCTCTTATACACATCT",
        ("CTGTCTCTTATAC", "TCGTCGGCAGCGTC", "GTCTCGTGGGCTCG"),
    ),
    "small_rna": (
        "TGGAATTCTCGGGTGCCAAGG",
        ("TGGAATTCTCGGG", "GTTCAGAGTTCTAC"),
    ),
}

POLY_A_SEED = "AAAAAAAAAAAA"
POLY_T_SEED = "TTTTTTTTTTTT"
POLY_G_TAIL_MIN = 10


@dataclass
class OverrepresentedSequence:
    """A sequence prefix appearing at elevated frequency."""

    sequence: str
    count: int
    fraction: float
    possible_source: str


@dataclass
class ScreeningSummary:
    """Results from adapter, poly-G, overrepresentation, and noise checks."""

    adapter_fraction: float = 0.0
    hits_by_kit: dict[str, float] = field(default_factory=dict)
    dominant_adapter_kit: str = "none"
    dominant_adapter_sequence: str = ""
    median_adapter_start: Optional[int] = None
    poly_g_fraction: float = 0.0
    mean_poly_g_tail_length: float = 0.0
    poly_a_fraction: float = 0.0
    overrepresented_sequences: list[OverrepresentedSequence] = field(default_factory=list)
    trinucleotide_entropy_norm: float = 0.0
    max_dinucleotide_deviation: float = 0.0
    random_sequence_score: float = 0.0
    is_likely_random_noise: bool = False


def _annotate_sequence_source(seq: str) -> str:
    """Guess the source of an overrepresented sequence."""
    if not seq:
        return "Empty sequence"
    if seq.count("N") / len(seq) >= 0.8:
        return "Poly-N (failed basecalling)"
    if seq.count("G") / len(seq) >= 0.8:
        return "Poly-G (2-color chemistry dark-cycle artifact)"
    if seq.count("A") / len(seq) >= 0.8 or seq.count("T") / len(seq) >= 0.8:
        return "Poly-A/T tail"
    for kit_name, (_, seeds) in ADAPTER_KITS.items():
        if any(seed in seq for seed in seeds):
            return f"Illumina {kit_name} adapter"
    return "No known adapter hit"


def _trailing_g_run(seq: str) -> int:
    """Count consecutive trailing G bases at the 3' end of a read."""
    count = 0
    for idx in range(len(seq) - 1, -1, -1):
        if seq[idx] == "G":
            count += 1
        else:
            break
    return count


def _screen_noise(
    records: Sequence[AnyRecord],
    mean_gc: float,
    gc_std: float,
    mean_length: float,
    duplicate_fraction: float,
    max_reads: int = 3_000,
) -> tuple[float, float, float, bool]:
    """Detect uniformly random i.i.d. A/C/G/T synthetic noise.

    Returns ``(trinucleotide_entropy_norm, max_dinuc_dev, score, is_random_noise)``.
    """
    n_records = len(records)
    if n_records == 0 or mean_length < 20.0:
        return 0.0, 0.0, 0.0, False

    dinuc_counts: Counter[str] = Counter()
    trinuc_counts: Counter[str] = Counter()
    total_di = 0
    total_tri = 0
    valid_bases = {"A", "C", "G", "T"}

    sample = records[:max_reads]
    for record in sample:
        seq = record.sequence
        seq_len = len(seq)
        if seq_len < 3:
            continue
        # Sample up to 150 bases per read so long contigs stay fast
        chunk = seq[:150]
        clen = len(chunk)
        for i in range(clen - 1):
            di = chunk[i : i + 2]
            if di[0] in valid_bases and di[1] in valid_bases:
                dinuc_counts[di] += 1
                total_di += 1
                if i + 2 < clen and chunk[i + 2] in valid_bases:
                    trinuc_counts[chunk[i : i + 3]] += 1
                    total_tri += 1

    if total_di < 1_000 or total_tri < 1_000:
        return 0.0, 0.0, 0.0, False

    entropy = 0.0
    for count in trinuc_counts.values():
        p = count / total_tri
        entropy -= p * math.log2(p)
    h3_norm = entropy / 6.0  # log2(64) = 6

    expected_di = 1.0 / 16.0
    max_dinuc_dev = 0.0
    for b1 in ("A", "C", "G", "T"):
        for b2 in ("A", "C", "G", "T"):
            obs = dinuc_counts.get(b1 + b2, 0) / total_di
            dev = abs(obs - expected_di)
            if dev > max_dinuc_dev:
                max_dinuc_dev = dev

    expected_gc_std = 100.0 * math.sqrt(0.25 / max(1.0, mean_length))
    gc_std_ratio = (gc_std / expected_gc_std) if expected_gc_std > 0 else 0.0

    # Combine uniformity indicators into a 0..1 score
    h3_component = max(0.0, min(1.0, (h3_norm - 0.985) / 0.014))
    di_component = max(0.0, min(1.0, 1.0 - (max_dinuc_dev / 0.015)))
    gc_mean_component = max(0.0, min(1.0, 1.0 - (abs(mean_gc - 50.0) / 5.0)))
    gc_var_component = max(0.0, min(1.0, 1.0 - (abs(gc_std_ratio - 1.0) / 0.35)))
    dup_component = 1.0 if duplicate_fraction < 0.02 else 0.0

    score = (
        0.35 * h3_component
        + 0.35 * di_component
        + 0.15 * gc_mean_component
        + 0.10 * gc_var_component
        + 0.05 * dup_component
    )

    is_random = (
        n_records >= 100
        and mean_length >= 30.0
        and h3_norm >= 0.996
        and max_dinuc_dev <= 0.0065
        and abs(mean_gc - 50.0) <= 2.5
        and 0.75 <= gc_std_ratio <= 1.25
        and duplicate_fraction < 0.02
    )
    return h3_norm, max_dinuc_dev, round(score, 4), is_random


def screen_sequences(
    records: Sequence[AnyRecord],
    mean_gc: float = 50.0,
    gc_std: float = 0.0,
    mean_length: float = 0.0,
    duplicate_fraction: float = 0.0,
    overrep_min_fraction: float = 0.001,
    max_overrep: int = 10,
    max_screen_reads: int = 50_000,
) -> ScreeningSummary:
    """Run adapter, poly-G, overrepresented sequence, and randomness screening on sampled reads."""
    sample = records[:max_screen_reads]
    total = len(sample)
    if total == 0:
        return ScreeningSummary()

    kit_counts: dict[str, int] = {kit: 0 for kit in ADAPTER_KITS}
    kit_positions: dict[str, list[int]] = {kit: [] for kit in ADAPTER_KITS}
    reads_with_adapter = 0
    poly_g_hits = 0
    poly_g_eligible = 0
    poly_g_tail_sum = 0
    poly_a_hits = 0
    prefix_counts: Counter[str] = Counter()

    for record in sample:
        seq = record.sequence
        seq_len = len(seq)
        if seq_len == 0:
            continue

        # Overrepresented prefix (FastQC truncates >50bp reads to first 50bp)
        prefix_counts[seq[:50] if seq_len > 50 else seq] += 1

        # Adapter scan
        read_hit_any = False
        for kit_name, (_, seeds) in ADAPTER_KITS.items():
            best_pos = -1
            for seed in seeds:
                pos = seq.find(seed)
                if pos != -1 and (best_pos == -1 or pos < best_pos):
                    best_pos = pos
            if best_pos != -1:
                kit_counts[kit_name] += 1
                kit_positions[kit_name].append(best_pos)
                read_hit_any = True
        if read_hit_any:
            reads_with_adapter += 1

        # Poly-A / Poly-T
        if POLY_A_SEED in seq or POLY_T_SEED in seq:
            poly_a_hits += 1

        # Poly-G 3' tail check (Illumina 2-color artifact)
        if seq_len >= 20:
            poly_g_eligible += 1
            tail_run = _trailing_g_run(seq)
            if tail_run >= POLY_G_TAIL_MIN or seq[-15:].count("G") >= 13:
                poly_g_hits += 1
                poly_g_tail_sum += max(tail_run, 10)

    hits_by_kit = {
        kit: count / total for kit, count in kit_counts.items() if count > 0
    }
    dominant_kit = "none"
    dominant_seq = ""
    median_start: Optional[int] = None
    if hits_by_kit:
        top_kit = max(hits_by_kit, key=lambda k: hits_by_kit[k])
        if hits_by_kit[top_kit] >= 0.01:
            dominant_kit = top_kit
            dominant_seq = ADAPTER_KITS[top_kit][0]
            positions = sorted(kit_positions[top_kit])
            median_start = positions[len(positions) // 2]

    overrepresented: list[OverrepresentedSequence] = []
    if total >= 100:
        for seq_prefix, count in prefix_counts.most_common(max_overrep):
            if len(seq_prefix) < 15:
                continue
            frac = count / total
            if frac >= overrep_min_fraction:
                overrepresented.append(
                    OverrepresentedSequence(
                        sequence=seq_prefix,
                        count=count,
                        fraction=frac,
                        possible_source=_annotate_sequence_source(seq_prefix),
                    )
                )

    resolved_mean_len = mean_length or (sum(len(r) for r in sample) / total)
    h3_norm, max_di_dev, rand_score, is_random = _screen_noise(
        sample,
        mean_gc=mean_gc,
        gc_std=gc_std,
        mean_length=resolved_mean_len,
        duplicate_fraction=duplicate_fraction,
    )

    return ScreeningSummary(
        adapter_fraction=reads_with_adapter / total,
        hits_by_kit=hits_by_kit,
        dominant_adapter_kit=dominant_kit,
        dominant_adapter_sequence=dominant_seq,
        median_adapter_start=median_start,
        poly_g_fraction=(poly_g_hits / poly_g_eligible) if poly_g_eligible else 0.0,
        mean_poly_g_tail_length=(poly_g_tail_sum / poly_g_hits) if poly_g_hits else 0.0,
        poly_a_fraction=poly_a_hits / total,
        overrepresented_sequences=overrepresented,
        trinucleotide_entropy_norm=round(h3_norm, 5),
        max_dinucleotide_deviation=round(max_di_dev, 5),
        random_sequence_score=rand_score,
        is_likely_random_noise=is_random,
    )
