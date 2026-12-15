"""Library forensics: infer sequencing chemistry, encoding, structure, and assay from raw reads."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Optional, Sequence

from autobiopipe.qc import StreamBundle

_ILLUMINA_CASAVA_RE = re.compile(
    r"^([A-Za-z0-9_-]+):(\d+):([A-Za-z0-9-]+):(\d+):\d+:\d+:\d+(?:\s+([12]):[YN]:\d+:[ACGTN+]*)?"
)
_SRA_RE = re.compile(r"^([SED]RR\d+)\.\d+")
_PACBIO_RE = re.compile(r"^m\d{5,}_|/ccs\b")
_NANOPORE_UUID_RE = re.compile(
    r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b"
)

# Ordered longest-prefix first to avoid ambiguous matches
_INSTRUMENT_PREFIXES: tuple[tuple[str, str, str], ...] = (
    ("HWI-ST", "Illumina HiSeq 2000/2500", "4-color"),
    ("HWI-D", "Illumina HiSeq 2500", "4-color"),
    ("HWI-M", "Illumina MiSeq", "4-color"),
    ("ST-E", "Illumina HiSeq X", "4-color"),
    ("LH", "Illumina NovaSeq X", "2-color"),
    ("VH", "Illumina NextSeq 1000/2000", "2-color"),
    ("NB", "Illumina NextSeq 500/550", "2-color"),
    ("NS", "Illumina NextSeq 500/550", "2-color"),
    ("MN", "Illumina MiniSeq", "2-color"),
    ("FS", "Illumina iSeq 100", "2-color"),
    ("AV", "Element AVITI", "4-color"),
    ("A0", "Illumina NovaSeq 6000", "2-color"),
    ("M0", "Illumina MiSeq", "4-color"),
    ("K0", "Illumina HiSeq 4000", "4-color"),
    ("E0", "Illumina HiSeq X", "4-color"),
    ("J0", "Illumina HiSeq 3000", "4-color"),
    ("D0", "Illumina HiSeq 2500", "4-color"),
    ("C0", "Illumina HiSeq 1500", "4-color"),
    ("A", "Illumina NovaSeq 6000", "2-color"),
    ("M", "Illumina MiSeq", "4-color"),
)


@dataclass
class HeaderMetadata:
    """Instrument, flowcell, and lane metadata parsed from FASTQ read headers."""

    platform_hint: str = "unknown"
    chemistry_hint: str = "unknown"
    instrument_ids: list[str] = field(default_factory=list)
    flowcell_ids: list[str] = field(default_factory=list)
    lanes: list[int] = field(default_factory=list)
    run_numbers: list[int] = field(default_factory=list)
    read_number: Optional[int] = None
    is_sra_header: bool = False


@dataclass
class LibraryForensics:
    """Inferred sequencing metadata and assay identity from raw FASTQ/FASTA reads."""

    phred_encoding: str = "n/a"
    phred_offset: int = 33
    platform: str = "unknown"
    chemistry: str = "unknown"
    quality_binning: str = "n/a"
    unique_quality_scores: int = 0
    adapter_kit: str = "none"
    adapter_fraction: float = 0.0
    read_structure: str = "unknown"
    bisulfite_converted: bool = False
    bisulfite_strand: str = "none"
    c_to_ct_ratio: float = 0.5
    five_prime_bias_score: float = 0.0
    five_prime_primer_entropy: float = 1.0
    inferred_assay: str = "unknown"
    assay_confidence: str = "low"
    assay_scores: dict[str, float] = field(default_factory=dict)
    assay_evidence: list[str] = field(default_factory=list)
    headers: HeaderMetadata = field(default_factory=HeaderMetadata)


def _match_instrument(instrument_id: str) -> tuple[str, str]:
    """Map an Illumina/Element instrument prefix to platform and chemistry."""
    upper = instrument_id.upper()
    for prefix, platform, chemistry in _INSTRUMENT_PREFIXES:
        if upper.startswith(prefix):
            return platform, chemistry
    return "Illumina (generic)", "unknown"


def parse_read_headers(headers: Sequence[str]) -> HeaderMetadata:
    """Extract platform, instrument, flowcell, and lane metadata from sampled read headers."""
    if not headers:
        return HeaderMetadata()

    instruments: set[str] = set()
    flowcells: set[str] = set()
    lanes: set[int] = set()
    runs: set[int] = set()
    read_nums: set[int] = set()
    platform_hint = "unknown"
    chemistry_hint = "unknown"
    is_sra = False
    ont_hits = 0
    pacbio_hits = 0

    for raw_header in headers[:2_000]:
        header = raw_header.strip()
        if not header:
            continue

        if _SRA_RE.match(header):
            is_sra = True
            # SRA headers often embed the original Illumina name as the second token
            parts = header.split(maxsplit=1)
            candidate = parts[1] if len(parts) > 1 else ""
        else:
            candidate = header

        match = _ILLUMINA_CASAVA_RE.match(candidate)
        if match:
            inst, run_str, flowcell, lane_str, read_str = match.groups()
            instruments.add(inst)
            runs.add(int(run_str))
            flowcells.add(flowcell)
            lanes.add(int(lane_str))
            if read_str:
                read_nums.add(int(read_str))
            if platform_hint == "unknown":
                platform_hint, chemistry_hint = _match_instrument(inst)
            continue

        if _PACBIO_RE.search(header):
            pacbio_hits += 1
        elif "runid=" in header or _NANOPORE_UUID_RE.match(header):
            ont_hits += 1

    sample_n = max(1, min(len(headers), 2_000))
    if platform_hint == "unknown":
        if pacbio_hits / sample_n >= 0.3:
            platform_hint = "PacBio"
            chemistry_hint = "long-read"
        elif ont_hits / sample_n >= 0.3:
            platform_hint = "Oxford Nanopore"
            chemistry_hint = "long-read"
        elif is_sra:
            platform_hint = "SRA/ENA (instrument stripped)"

    resolved_read_num: Optional[int] = None
    if len(read_nums) == 1:
        resolved_read_num = next(iter(read_nums))

    return HeaderMetadata(
        platform_hint=platform_hint,
        chemistry_hint=chemistry_hint,
        instrument_ids=sorted(instruments),
        flowcell_ids=sorted(flowcells),
        lanes=sorted(lanes),
        run_numbers=sorted(runs),
        read_number=resolved_read_num,
        is_sra_header=is_sra,
    )


def _analyze_quality_binning(qual_char_counts: Sequence[int]) -> tuple[str, int]:
    """Detect whether FASTQ quality scores are binned (NovaSeq/NextSeq) or continuous."""
    total = sum(qual_char_counts)
    if total == 0:
        return "n/a", 0

    present = [count for count in qual_char_counts if count > 0]
    unique_count = len(present)
    # Count bins that represent at least 0.5% of bases each
    dominant_bins = sum(1 for count in present if (count / total) >= 0.005)

    if total >= 100 and dominant_bins <= 5:
        return "4-bin (NovaSeq/NextSeq 1000+)", unique_count
    if total >= 100 and dominant_bins <= 9:
        return "8-bin (HiSeq X/NextSeq 500)", unique_count
    return "continuous (MiSeq/HiSeq)", unique_count


def _analyze_bisulfite(base_counts: dict[str, int]) -> tuple[bool, str, float]:
    """Detect bisulfite conversion via strong C-to-T (or G-to-A) depletion."""
    a_cnt = base_counts.get("A", 0)
    c_cnt = base_counts.get("C", 0)
    g_cnt = base_counts.get("G", 0)
    t_cnt = base_counts.get("T", 0)
    total = a_cnt + c_cnt + g_cnt + t_cnt
    if total < 200:
        return False, "none", 0.5

    ct = c_cnt + t_cnt
    ga = g_cnt + a_cnt
    c_frac = c_cnt / total
    g_frac = g_cnt / total
    c_to_ct = (c_cnt / ct) if ct else 0.5
    g_to_ga = (g_cnt / ga) if ga else 0.5

    if c_frac < 0.08 and c_to_ct < 0.16 and ((t_cnt - a_cnt) / total) > 0.10:
        return True, "top_c_depleted", round(c_to_ct, 4)
    if g_frac < 0.08 and g_to_ga < 0.16 and ((a_cnt - t_cnt) / total) > 0.10:
        return True, "bottom_g_depleted", round(c_to_ct, 4)
    return False, "none", round(c_to_ct, 4)


def _analyze_five_prime_profile(pos_base_counts: Sequence[Sequence[int]]) -> tuple[float, float]:
    """Compute 5' positional entropy (amplicon primer signal) and 5' composition bias (RNA-seq).

    Returns ``(five_prime_bias_score, five_prime_primer_entropy)``.
    """
    n_pos = len(pos_base_counts)
    if n_pos < 8:
        return 0.0, 1.0

    def _cycle_freqs(counts: Sequence[int]) -> Optional[tuple[float, float, float, float]]:
        total = counts[0] + counts[1] + counts[2] + counts[3]
        if total < 10:
            return None
        return (
            counts[0] / total,
            counts[1] / total,
            counts[2] / total,
            counts[3] / total,
        )

    # Positional entropy over first 12 bases
    five_prime_end = min(12, n_pos)
    entropies: list[float] = []
    five_prime_freqs: list[tuple[float, float, float, float]] = []
    for idx in range(five_prime_end):
        freqs = _cycle_freqs(pos_base_counts[idx])
        if freqs is None:
            continue
        five_prime_freqs.append(freqs)
        ent = -sum(p * math.log2(p) for p in freqs if p > 0) / 2.0
        entropies.append(ent)

    mean_entropy = (sum(entropies) / len(entropies)) if entropies else 1.0

    # Compare cycles 0..11 against interior baseline cycles 20..min(60, n_pos)
    if n_pos < 30 or not five_prime_freqs:
        return 0.0, round(mean_entropy, 4)

    base_start = 20
    base_end = min(60, n_pos)
    baseline_sums = [0.0, 0.0, 0.0, 0.0]
    baseline_n = 0
    for idx in range(base_start, base_end):
        freqs = _cycle_freqs(pos_base_counts[idx])
        if freqs is None:
            continue
        for b in range(4):
            baseline_sums[b] += freqs[b]
        baseline_n += 1

    if baseline_n == 0:
        return 0.0, round(mean_entropy, 4)

    baseline = [s / baseline_n for s in baseline_sums]
    l1_shifts = [
        sum(abs(freqs[b] - baseline[b]) for b in range(4))
        for freqs in five_prime_freqs
    ]
    raw_bias = sum(l1_shifts) / len(l1_shifts)
    # Subtract finite-sample multinomial L1 noise floor (~1.38 / sqrt(n_reads))
    sample_depth = sum(pos_base_counts[0][:4])
    noise_floor = 1.4 / math.sqrt(max(1, sample_depth))
    bias_score = max(0.0, raw_bias - noise_floor)
    return round(bias_score, 4), round(mean_entropy, 4)


def _infer_read_structure(
    mean_len: float,
    median_len: float,
    length_cv: float,
    adapter_kit: str,
    adapter_fraction: float,
    five_prime_entropy: float,
    read_number: Optional[int],
) -> str:
    """Classify the physical read structure from length and positional composition."""
    if mean_len <= 0:
        return "unknown"
    if mean_len >= 800:
        return "long_read"
    if length_cv < 0.02 and int(round(median_len)) in {26, 28} and read_number != 2:
        return "10x_barcode_umi_r1"
    if (17 <= median_len <= 45) or (adapter_kit == "small_rna" and adapter_fraction >= 0.05):
        return "small_rna_insert"
    if five_prime_entropy < 0.55 and median_len >= 50:
        return "amplicon_fixed_primer"
    if length_cv < 0.02:
        return "fixed_short_read"
    return "variable_short_read"


def analyze_forensics(bundle: StreamBundle) -> LibraryForensics:
    """Infer chemistry, instrument, encoding, structure, bisulfite status, and likely assay."""
    qc = bundle.qc_result
    headers = parse_read_headers(bundle.headers_sample)

    if qc.total_records == 0:
        return LibraryForensics(headers=headers)

    is_fastq = qc.file_type.lower() == "fastq"
    phred_encoding = bundle.phred.encoding if is_fastq else "n/a"
    phred_offset = bundle.phred.offset if is_fastq else 33
    quality_binning, unique_q = (
        _analyze_quality_binning(bundle.qual_char_counts) if is_fastq else ("n/a", 0)
    )

    screening = qc.screening
    adapter_kit = screening.dominant_adapter_kit if screening else "none"
    adapter_fraction = screening.adapter_fraction if screening else 0.0
    poly_g_fraction = screening.poly_g_fraction if screening else 0.0
    poly_a_fraction = screening.poly_a_fraction if screening else 0.0
    is_random = screening.is_likely_random_noise if screening else False

    bisulfite_converted, bisulfite_strand, c_to_ct = _analyze_bisulfite(bundle.global_base_counts)
    five_prime_bias, five_prime_entropy = _analyze_five_prime_profile(bundle.pos_base_counts)

    # Infer chemistry and platform
    chemistry = headers.chemistry_hint
    platform = headers.platform_hint
    if qc.length.mean >= 800:
        chemistry = "long-read"
        if platform == "unknown":
            platform = "Long-read (ONT/PacBio)"
    elif is_fastq:
        if chemistry == "unknown":
            if poly_g_fraction >= 0.02 or quality_binning.startswith("4-bin"):
                chemistry = "2-color"
                if platform in {"unknown", "SRA/ENA (instrument stripped)"}:
                    platform = "Illumina NovaSeq / NextSeq (inferred from 2-color signature)"
            elif quality_binning.startswith("continuous"):
                chemistry = "4-color"
                if platform in {"unknown", "SRA/ENA (instrument stripped)"}:
                    platform = "Illumina MiSeq / HiSeq (inferred from continuous Q-scores)"
            elif quality_binning.startswith("8-bin"):
                chemistry = "4-color"

    read_structure = _infer_read_structure(
        mean_len=qc.length.mean,
        median_len=qc.length.median,
        length_cv=qc.length.coefficient_of_variation,
        adapter_kit=adapter_kit,
        adapter_fraction=adapter_fraction,
        five_prime_entropy=five_prime_entropy,
        read_number=headers.read_number,
    )

    # Score likely assays (only meaningful for sequencing reads, primarily FASTQ)
    scores: dict[str, float] = {
        "wgs": 0.0,
        "rnaseq": 0.0,
        "amplicon": 0.0,
        "atac": 0.0,
        "small_rna": 0.0,
        "scrna": 0.0,
        "bisulfite": 0.0,
        "long_read": 0.0,
    }
    evidence_map: dict[str, list[str]] = {k: [] for k in scores}

    if not is_fastq or is_random or qc.total_records < 20:
        evidence = []
        if is_random:
            evidence.append("Sequence composition appears uniformly random; assay inference skipped.")
        elif not is_fastq:
            evidence.append("FASTA input has no sequencing quality metadata; treated as generic.")
        else:
            evidence.append("Too few reads (<20) for reliable assay inference.")
        return LibraryForensics(
            phred_encoding=phred_encoding,
            phred_offset=phred_offset,
            platform=platform,
            chemistry=chemistry,
            quality_binning=quality_binning,
            unique_quality_scores=unique_q,
            adapter_kit=adapter_kit,
            adapter_fraction=adapter_fraction,
            read_structure=read_structure,
            bisulfite_converted=bisulfite_converted,
            bisulfite_strand=bisulfite_strand,
            c_to_ct_ratio=c_to_ct,
            five_prime_bias_score=five_prime_bias,
            five_prime_primer_entropy=five_prime_entropy,
            inferred_assay="unknown",
            assay_confidence="low",
            assay_scores=scores,
            assay_evidence=evidence,
            headers=headers,
        )

    dup = qc.duplicate_fraction
    mean_len = qc.length.mean
    median_len = qc.length.median
    gc_mean = qc.gc.mean
    length_cv = qc.length.coefficient_of_variation

    # 1. Long read
    if mean_len >= 800:
        scores["long_read"] += 0.90
        evidence_map["long_read"].append(f"Mean read length is {mean_len:.0f} bp (>=800 bp).")
    if chemistry == "long-read":
        scores["long_read"] += 0.10

    # 2. Single-cell RNA-seq (10x barcode + UMI R1)
    if read_structure == "10x_barcode_umi_r1":
        scores["scrna"] += 0.92
        evidence_map["scrna"].append(
            f"Uniform {int(round(median_len))} bp Read 1 structure matches 10x barcode + UMI layout."
        )
    if poly_a_fraction >= 0.05 and dup >= 0.40:
        scores["scrna"] += 0.20
        evidence_map["scrna"].append(f"Elevated poly-A/T content ({poly_a_fraction:.1%}) and duplication.")

    # 3. Bisulfite sequencing
    if bisulfite_converted:
        scores["bisulfite"] += 0.92
        evidence_map["bisulfite"].append(
            f"Strong bisulfite base depletion detected ({bisulfite_strand}, C/(C+T)={c_to_ct:.2f})."
        )

    # 4. Small RNA
    if adapter_kit == "small_rna" and adapter_fraction >= 0.05:
        scores["small_rna"] += 0.70
        evidence_map["small_rna"].append(
            f"Small-RNA 3' adapter detected in {adapter_fraction:.1%} of reads."
        )
    if 17 <= median_len <= 45 and read_structure != "10x_barcode_umi_r1":
        scores["small_rna"] += 0.55
        evidence_map["small_rna"].append(
            f"Short median read length ({median_len:.0f} bp) matches miRNA/small-RNA insert range."
        )
    if dup >= 0.40 and (17 <= median_len <= 55 or adapter_kit == "small_rna"):
        scores["small_rna"] += 0.15
        evidence_map["small_rna"].append(f"High duplication ({dup:.1%}) typical of miRNA libraries.")

    # 5. Amplicon / 16S
    if five_prime_entropy < 0.55 and mean_len >= 50:
        scores["amplicon"] += 0.70
        evidence_map["amplicon"].append(
            f"Conserved 5' primer sequence (cycles 1-12 entropy={five_prime_entropy:.2f})."
        )
    if dup >= 0.50 and length_cv < 0.08 and mean_len >= 80:
        scores["amplicon"] += 0.25
        evidence_map["amplicon"].append(
            f"High exact duplication ({dup:.1%}) with uniform length (CV={length_cv:.3f})."
        )
    if 220 <= median_len <= 310 and "MiSeq" in platform:
        scores["amplicon"] += 0.10
        evidence_map["amplicon"].append("MiSeq 250-300 bp profile common in 16S/amplicon runs.")

    # 6. ATAC-seq
    if adapter_kit == "nextera" and adapter_fraction >= 0.03:
        scores["atac"] += 0.65
        evidence_map["atac"].append(
            f"Nextera transposase adapter detected in {adapter_fraction:.1%} of reads."
        )
        if adapter_fraction >= 0.10:
            scores["atac"] += 0.15
            evidence_map["atac"].append(
                "Elevated Nextera readthrough indicates short nucleosome-free inserts."
            )
        if 0.05 <= dup <= 0.65 and mean_len >= 50:
            scores["atac"] += 0.10
            evidence_map["atac"].append(
                f"Moderate duplication ({dup:.1%}) consistent with ATAC-seq tagmentation."
            )
    if 0.05 <= five_prime_bias <= 0.25 and adapter_kit == "nextera":
        scores["atac"] += 0.10
        evidence_map["atac"].append("5' Tn5 insertion composition bias present.")

    # 7. RNA-seq
    if five_prime_bias >= 0.07 and five_prime_entropy >= 0.70 and mean_len >= 50:
        scores["rnaseq"] += 0.48
        evidence_map["rnaseq"].append(
            f"5' random-hexamer priming bias detected (L1 shift={five_prime_bias:.2f}, entropy={five_prime_entropy:.2f})."
        )
    if 0.15 <= dup <= 0.90 and mean_len >= 50 and five_prime_entropy >= 0.65:
        scores["rnaseq"] += 0.25
        evidence_map["rnaseq"].append(
            f"Moderate-to-high duplication ({dup:.1%}) expected from abundant transcripts."
        )
    if poly_a_fraction >= 0.02 and mean_len >= 50:
        scores["rnaseq"] += 0.18
        evidence_map["rnaseq"].append(f"Poly-A/T tails present in {poly_a_fraction:.1%} of reads.")
    if adapter_kit == "truseq" and mean_len >= 50:
        scores["rnaseq"] += 0.08
        evidence_map["rnaseq"].append("TruSeq adapter signature present.")

    # 8. WGS
    if (
        mean_len >= 75
        and mean_len < 800
        and five_prime_bias < 0.07
        and five_prime_entropy >= 0.80
        and dup < 0.22
        and not bisulfite_converted
        and adapter_kit != "small_rna"
        and not (adapter_kit == "nextera" and adapter_fraction >= 0.10)
    ):
        scores["wgs"] += 0.55
        evidence_map["wgs"].append(
            f"Uniform per-cycle base composition (5' bias={five_prime_bias:.2f}) and low duplication ({dup:.1%})."
        )
        if 30.0 <= gc_mean <= 65.0:
            scores["wgs"] += 0.15
            evidence_map["wgs"].append(f"Genomic GC content ({gc_mean:.1f}%) within expected range.")
        if length_cv < 0.05:
            scores["wgs"] += 0.10
            evidence_map["wgs"].append(f"Fixed short-read length ({mean_len:.0f} bp).")

    # Normalize and select winner
    ranked = sorted(scores.items(), key=lambda kv: kv[1], reverse=True)
    best_assay, best_score = ranked[0]
    second_score = ranked[1][1] if len(ranked) > 1 else 0.0
    margin = best_score - second_score

    if best_score < 0.30:
        inferred_assay = "unknown"
        confidence = "low"
        evidence = ["No single assay signature reached the confidence threshold."]
    else:
        inferred_assay = best_assay
        if best_score >= 0.65 and margin >= 0.15:
            confidence = "high"
        elif best_score >= 0.45:
            confidence = "medium"
        else:
            confidence = "low"
        evidence = evidence_map[best_assay]

    rounded_scores = {k: round(min(1.0, v), 3) for k, v in scores.items() if v > 0}
    return LibraryForensics(
        phred_encoding=phred_encoding,
        phred_offset=phred_offset,
        platform=platform,
        chemistry=chemistry,
        quality_binning=quality_binning,
        unique_quality_scores=unique_q,
        adapter_kit=adapter_kit,
        adapter_fraction=adapter_fraction,
        read_structure=read_structure,
        bisulfite_converted=bisulfite_converted,
        bisulfite_strand=bisulfite_strand,
        c_to_ct_ratio=c_to_ct,
        five_prime_bias_score=five_prime_bias,
        five_prime_primer_entropy=five_prime_entropy,
        inferred_assay=inferred_assay,
        assay_confidence=confidence,
        assay_scores=rounded_scores,
        assay_evidence=evidence,
        headers=headers,
    )
