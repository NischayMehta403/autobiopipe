"""Quality control metrics and single-pass streaming accumulator."""

from __future__ import annotations

import math
import random
import statistics
from collections import Counter
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Dict, Iterable, Optional, Sequence

from autobiopipe.hll import HyperLogLog
from autobiopipe.parser import (
    AnyRecord,
    FastqRecord,
    PhredEncoding,
    detect_phred_encoding_from_bounds,
)
from autobiopipe.screening import ScreeningSummary, screen_sequences

if TYPE_CHECKING:
    from autobiopipe.biology import BiologicalSummary
    from autobiopipe.contamination import ContaminationSummary
    from autobiopipe.forensics import LibraryForensics


@dataclass
class GCStats:
    """Summary statistics for GC content."""

    mean: float
    std_dev: float
    min_value: float
    max_value: float
    histogram: Dict[int, int]
    warnings: list[str] = field(default_factory=list)


@dataclass
class LengthStats:
    """Summary statistics for read or sequence lengths."""

    mean: float
    std_dev: float
    min_value: int
    max_value: int
    median: float
    coefficient_of_variation: float
    total_bases: int
    histogram: Dict[int, int]
    warnings: list[str] = field(default_factory=list)


@dataclass
class QualityStats:
    """Summary statistics for FASTQ quality scores."""

    mean_per_read: float
    std_dev_per_read: float
    min_avg_quality: float
    max_avg_quality: float
    reads_below_threshold: int
    reads_below_threshold_pct: float
    per_position_means: list[float]
    threshold_used: float
    phred_encoding: str = "Phred+33"
    phred_offset: int = 33
    warnings: list[str] = field(default_factory=list)


@dataclass
class QCResult:
    """Complete QC output for one sequence file."""

    file_name: str
    file_type: str
    total_records: int
    gc: GCStats
    length: LengthStats
    quality: Optional[QualityStats]
    n_fraction: float
    sequence_scale: str = "unknown"
    duplicate_fraction: float = 0.0
    estimated_unique_records: int = 0
    assay_used: str = "generic"
    screening: Optional[ScreeningSummary] = None
    biology: Optional["BiologicalSummary"] = None
    forensics: Optional["LibraryForensics"] = None
    contamination: Optional["ContaminationSummary"] = None
    gc_fine_histogram: Dict[int, int] = field(default_factory=dict)
    length_counts: Dict[int, int] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


@dataclass
class StreamBundle:
    """Output of a single-pass streaming QC scan, including bounded reservoir."""

    qc_result: QCResult
    reservoir: list[AnyRecord]
    phred: PhredEncoding
    qual_char_counts: list[int]
    pos_base_counts: list[list[int]]
    global_base_counts: dict[str, int]
    headers_sample: list[str]


class _OnlineStats:
    """Welford online accumulator for mean, sample std_dev, min, and max."""

    __slots__ = ("count", "mean", "m2", "min_val", "max_val")

    def __init__(self) -> None:
        self.count = 0
        self.mean = 0.0
        self.m2 = 0.0
        self.min_val = math.inf
        self.max_val = -math.inf

    def update(self, value: float) -> None:
        self.count += 1
        delta = value - self.mean
        self.mean += delta / self.count
        delta2 = value - self.mean
        self.m2 += delta * delta2
        if value < self.min_val:
            self.min_val = value
        if value > self.max_val:
            self.max_val = value

    @property
    def std_dev(self) -> float:
        if self.count < 2:
            return 0.0
        return math.sqrt(max(0.0, self.m2 / (self.count - 1)))


def _median_from_counts(counts: Counter[int], total: int) -> float:
    """Compute exact median from an integer frequency counter."""
    if total == 0:
        return 0.0
    sorted_items = sorted(counts.items())
    mid1 = (total - 1) // 2
    mid2 = total // 2
    cumulative = 0
    v1: Optional[int] = None
    v2: Optional[int] = None
    for length, freq in sorted_items:
        cumulative += freq
        if v1 is None and cumulative > mid1:
            v1 = length
        if v2 is None and cumulative > mid2:
            v2 = length
            break
    if v1 is None or v2 is None:  # pragma: no cover
        return 0.0
    return (v1 + v2) / 2.0


def _histogram_from_length_counts(counts: Counter[int], max_len: int) -> dict[int, int]:
    """Group exact length counts into fixed-width bins matching legacy layout."""
    step = max(1, max_len // 10 or 1)
    hist: dict[int, int] = {}
    for length, freq in counts.items():
        bucket = (length // step) * step
        hist[bucket] = hist.get(bucket, 0) + freq
    return dict(sorted(hist.items()))


class StreamingQCAccumulator:
    """Single-pass streaming QC accumulator with HLL duplication and Algorithm R reservoir."""

    _BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}

    def __init__(
        self,
        file_name: str,
        file_type: str,
        quality_threshold: float = 20.0,
        reservoir_size: int = 200_000,
        profile_sample_limit: int = 10_000,
        seed: int = 42,
    ) -> None:
        self.file_name = file_name
        self.file_type = file_type
        self.quality_threshold = quality_threshold
        self.reservoir_size = max(0, reservoir_size)
        self.profile_sample_limit = max(1, profile_sample_limit)
        self._rng = random.Random(seed)

        self.total_records = 0
        self.total_bases = 0
        self.ambiguous_bases = 0
        self.global_base_counts: dict[str, int] = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}

        self._gc_stats = _OnlineStats()
        self._gc_hist_5: dict[int, int] = {}
        self._gc_hist_1: dict[int, int] = {}

        self._len_stats = _OnlineStats()
        self._length_counts: Counter[int] = Counter()

        self._fastq_count = 0
        self._ascii_qual_stats = _OnlineStats()
        self._ascii_mean_bins: Counter[int] = Counter()
        self._qual_char_counts: list[int] = [0] * 128
        self._min_ascii: Optional[int] = None
        self._max_ascii: Optional[int] = None
        self._pos_qual_sums: list[int] = []
        self._pos_qual_counts: list[int] = []
        self._pos_base_counts: list[list[int]] = []

        self._hll = HyperLogLog(precision=12, exact_limit=5_000)
        self._reservoir: list[AnyRecord] = []
        self._headers_sample: list[str] = []
        self._max_headers_sample = 5_000

    def update(self, record: AnyRecord) -> None:
        """Ingest one parsed FASTA or FASTQ record in O(L) time and O(1) incremental memory."""
        self.total_records += 1
        seq = record.sequence
        seq_len = len(seq)

        # C-speed base counts
        a_cnt = seq.count("A")
        c_cnt = seq.count("C")
        g_cnt = seq.count("G")
        t_cnt = seq.count("T")
        n_cnt = seq.count("N")

        self.total_bases += seq_len
        self.ambiguous_bases += n_cnt
        self.global_base_counts["A"] += a_cnt
        self.global_base_counts["C"] += c_cnt
        self.global_base_counts["G"] += g_cnt
        self.global_base_counts["T"] += t_cnt
        self.global_base_counts["N"] += n_cnt

        gc_pct = ((g_cnt + c_cnt) / seq_len) * 100.0 if seq_len else 0.0
        self._gc_stats.update(gc_pct)
        bucket5 = int(gc_pct // 5) * 5
        self._gc_hist_5[bucket5] = self._gc_hist_5.get(bucket5, 0) + 1
        bucket1 = min(100, int(gc_pct))
        self._gc_hist_1[bucket1] = self._gc_hist_1.get(bucket1, 0) + 1

        self._len_stats.update(float(seq_len))
        self._length_counts[seq_len] += 1

        # HyperLogLog duplication tracking over exact sequence
        self._hll.add(seq)

        # Sample headers for instrument / flowcell / lane forensics
        if len(self._headers_sample) < self._max_headers_sample:
            header = (
                f"{record.identifier} {record.description}".strip()
                if record.description
                else record.identifier
            )
            self._headers_sample.append(header)

        # Per-position base composition (capped at profile_sample_limit for speed)
        if self.total_records <= self.profile_sample_limit:
            profile_len = min(seq_len, 600)
            if profile_len > len(self._pos_base_counts):
                grow = profile_len - len(self._pos_base_counts)
                self._pos_base_counts.extend([0, 0, 0, 0, 0] for _ in range(grow))
            base_map = self._BASE_INDEX
            pos_bases = self._pos_base_counts
            for idx in range(profile_len):
                b_idx = base_map.get(seq[idx])
                if b_idx is not None:
                    pos_bases[idx][b_idx] += 1

        # FASTQ quality accumulation (raw ASCII so Phred+33/+64 is finalized at the end)
        if isinstance(record, FastqRecord):
            self._fastq_count += 1
            qual = record.quality
            if qual:
                raw = qual.encode("latin-1")
                mean_ascii = sum(raw) / len(raw)
                self._ascii_qual_stats.update(mean_ascii)
                self._ascii_mean_bins[int(round(mean_ascii * 10))] += 1

                if self._fastq_count <= self.profile_sample_limit:
                    qmin = min(raw)
                    qmax = max(raw)
                    if self._min_ascii is None or qmin < self._min_ascii:
                        self._min_ascii = qmin
                    if self._max_ascii is None or qmax > self._max_ascii:
                        self._max_ascii = qmax

                    qlen = len(raw)
                    if qlen > len(self._pos_qual_sums):
                        grow = qlen - len(self._pos_qual_sums)
                        self._pos_qual_sums.extend([0] * grow)
                        self._pos_qual_counts.extend([0] * grow)
                    pos_sums = self._pos_qual_sums
                    pos_cnts = self._pos_qual_counts
                    char_counts = self._qual_char_counts
                    for idx, byte_val in enumerate(raw):
                        pos_sums[idx] += byte_val
                        pos_cnts[idx] += 1
                        if byte_val < 128:
                            char_counts[byte_val] += 1
            else:
                self._ascii_qual_stats.update(33.0)
                self._ascii_mean_bins[330] += 1

        # Algorithm R reservoir sampling
        if self.reservoir_size > 0:
            if len(self._reservoir) < self.reservoir_size:
                self._reservoir.append(record)
            else:
                slot = self._rng.randrange(self.total_records)
                if slot < self.reservoir_size:
                    self._reservoir[slot] = record

    def finalize(self, run_screening: bool = True) -> StreamBundle:
        """Finalize streaming statistics and return the QCResult plus bounded reservoir."""
        warnings: list[str] = []

        if self.total_records == 0:
            gc_stats = GCStats(0.0, 0.0, 0.0, 0.0, {}, ["No records available for GC analysis."])
            length_stats = LengthStats(
                mean=0.0,
                std_dev=0.0,
                min_value=0,
                max_value=0,
                median=0.0,
                coefficient_of_variation=0.0,
                total_bases=0,
                histogram={},
                warnings=["No records available for length analysis."],
            )
            quality_stats: Optional[QualityStats] = None
            if self.file_type.lower() == "fastq":
                quality_stats = QualityStats(
                    mean_per_read=0.0,
                    std_dev_per_read=0.0,
                    min_avg_quality=0.0,
                    max_avg_quality=0.0,
                    reads_below_threshold=0,
                    reads_below_threshold_pct=0.0,
                    per_position_means=[],
                    threshold_used=self.quality_threshold,
                    warnings=["No FASTQ records available for quality analysis."],
                )
                warnings.extend(quality_stats.warnings)
            warnings.extend(gc_stats.warnings)
            warnings.extend(length_stats.warnings)
            warnings.append("Input dataset contains no parseable records.")
            phred = detect_phred_encoding_from_bounds(0, 0)
            qc_result = QCResult(
                file_name=self.file_name,
                file_type=self.file_type,
                total_records=0,
                gc=gc_stats,
                length=length_stats,
                quality=quality_stats,
                n_fraction=0.0,
                warnings=warnings,
            )
            return StreamBundle(
                qc_result=qc_result,
                reservoir=[],
                phred=phred,
                qual_char_counts=self._qual_char_counts,
                pos_base_counts=[],
                global_base_counts=dict(self.global_base_counts),
                headers_sample=[],
            )

        # GC stats
        gc_warnings: list[str] = []
        mean_gc = self._gc_stats.mean
        gc_std = self._gc_stats.std_dev
        if mean_gc < 20.0 or mean_gc > 80.0:
            gc_warnings.append("Mean GC content is highly atypical.")
        if gc_std > 20.0:
            gc_warnings.append("GC-content variability is unusually high across records.")
        gc_stats = GCStats(
            mean=mean_gc,
            std_dev=gc_std,
            min_value=self._gc_stats.min_val,
            max_value=self._gc_stats.max_val,
            histogram=dict(sorted(self._gc_hist_5.items())),
            warnings=gc_warnings,
        )
        warnings.extend(gc_warnings)

        # Length stats
        len_warnings: list[str] = []
        mean_len = self._len_stats.mean
        len_std = self._len_stats.std_dev
        min_len = int(self._len_stats.min_val)
        max_len = int(self._len_stats.max_val)
        cv = (len_std / mean_len) if mean_len else 0.0
        if mean_len and cv > 0.5:
            len_warnings.append("Read lengths are highly variable.")
        if min_len < 10:
            len_warnings.append("Very short records are present.")
        length_stats = LengthStats(
            mean=mean_len,
            std_dev=len_std,
            min_value=min_len,
            max_value=max_len,
            median=_median_from_counts(self._length_counts, self.total_records),
            coefficient_of_variation=cv,
            total_bases=self.total_bases,
            histogram=_histogram_from_length_counts(self._length_counts, max_len),
            warnings=len_warnings,
        )
        warnings.extend(len_warnings)

        # N fraction
        n_fraction = (self.ambiguous_bases / self.total_bases) if self.total_bases else 0.0
        if n_fraction > 0.05:
            warnings.append(f"Ambiguous base fraction is elevated ({n_fraction:.2%}).")

        # Quality stats with Phred encoding detection
        phred = detect_phred_encoding_from_bounds(
            self._min_ascii or 0,
            self._max_ascii or 0,
        )
        quality_stats = None
        if self.file_type.lower() == "fastq":
            if self._fastq_count == 0:
                quality_stats = QualityStats(
                    mean_per_read=0.0,
                    std_dev_per_read=0.0,
                    min_avg_quality=0.0,
                    max_avg_quality=0.0,
                    reads_below_threshold=0,
                    reads_below_threshold_pct=0.0,
                    per_position_means=[],
                    threshold_used=self.quality_threshold,
                    phred_encoding=phred.encoding,
                    phred_offset=phred.offset,
                    warnings=["No FASTQ records available for quality analysis."],
                )
            else:
                offset = phred.offset
                # Propagate detected offset to reservoir records
                if offset != 33:
                    for rec in self._reservoir:
                        if isinstance(rec, FastqRecord):
                            rec.phred_offset = offset

                mean_q = self._ascii_qual_stats.mean - offset
                std_q = self._ascii_qual_stats.std_dev
                min_q = self._ascii_qual_stats.min_val - offset
                max_q = self._ascii_qual_stats.max_val - offset
                per_pos = [
                    (self._pos_qual_sums[i] / self._pos_qual_counts[i]) - offset
                    for i in range(len(self._pos_qual_sums))
                    if self._pos_qual_counts[i] > 0
                ]
                thresh_scaled = int(round((self.quality_threshold + offset) * 10))
                below = sum(
                    freq
                    for mean_bin, freq in self._ascii_mean_bins.items()
                    if mean_bin < thresh_scaled
                )
                below_pct = (below / self._fastq_count) * 100.0
                q_warnings: list[str] = []
                if mean_q < self.quality_threshold:
                    q_warnings.append("Average read quality is below the configured threshold.")
                if below_pct > 10.0:
                    q_warnings.append("More than 10% of reads fall below the quality threshold.")
                if phred.encoding in {"Phred+64", "Solexa+64"}:
                    q_warnings.append(
                        f"Legacy {phred.encoding} quality encoding detected (ASCII {phred.min_ascii}-{phred.max_ascii})."
                    )
                quality_stats = QualityStats(
                    mean_per_read=mean_q,
                    std_dev_per_read=std_q,
                    min_avg_quality=min_q,
                    max_avg_quality=max_q,
                    reads_below_threshold=below,
                    reads_below_threshold_pct=below_pct,
                    per_position_means=per_pos,
                    threshold_used=self.quality_threshold,
                    phred_encoding=phred.encoding,
                    phred_offset=offset,
                    warnings=q_warnings,
                )
            warnings.extend(quality_stats.warnings)

        est_unique = self._hll.estimate_cardinality()
        dup_fraction = self._hll.duplicate_fraction()

        screening: Optional[ScreeningSummary] = None
        if run_screening and self._reservoir:
            screening = screen_sequences(
                self._reservoir,
                mean_gc=mean_gc,
                gc_std=gc_std,
                mean_length=mean_len,
                duplicate_fraction=dup_fraction,
            )

        qc_result = QCResult(
            file_name=self.file_name,
            file_type=self.file_type,
            total_records=self.total_records,
            gc=gc_stats,
            length=length_stats,
            quality=quality_stats,
            n_fraction=n_fraction,
            duplicate_fraction=dup_fraction,
            estimated_unique_records=est_unique,
            screening=screening,
            gc_fine_histogram=dict(sorted(self._gc_hist_1.items())),
            length_counts=dict(sorted(self._length_counts.items())),
            warnings=warnings,
        )
        return StreamBundle(
            qc_result=qc_result,
            reservoir=self._reservoir,
            phred=phred,
            qual_char_counts=self._qual_char_counts,
            pos_base_counts=self._pos_base_counts,
            global_base_counts=dict(self.global_base_counts),
            headers_sample=self._headers_sample,
        )


def run_qc_streaming(
    records: Iterable[AnyRecord],
    file_name: str,
    file_type: str,
    quality_threshold: float = 20.0,
    reservoir_size: int = 200_000,
    profile_sample_limit: int = 10_000,
) -> StreamBundle:
    """Compute QC metrics in a single streaming pass over ``records``."""
    acc = StreamingQCAccumulator(
        file_name=file_name,
        file_type=file_type,
        quality_threshold=quality_threshold,
        reservoir_size=reservoir_size,
        profile_sample_limit=profile_sample_limit,
    )
    for record in records:
        acc.update(record)
    return acc.finalize()


def _safe_std(values: Iterable[float]) -> float:
    """Return the sample standard deviation or 0.0 for short inputs."""
    materialized = list(values)
    return statistics.stdev(materialized) if len(materialized) > 1 else 0.0


def _build_histogram(values: Iterable[float], step: int) -> dict[int, int]:
    """Bucket numeric values into fixed-width integer bins."""
    histogram: dict[int, int] = {}
    for value in values:
        bucket = int(value // step) * step
        histogram[bucket] = histogram.get(bucket, 0) + 1
    return dict(sorted(histogram.items()))


def compute_gc_stats(records: Sequence[AnyRecord]) -> GCStats:
    """Compute GC-content summary statistics."""
    if not records:
        return GCStats(0.0, 0.0, 0.0, 0.0, {}, ["No records available for GC analysis."])

    gc_values = [record.gc_content() for record in records]
    warnings: list[str] = []
    mean_gc = statistics.mean(gc_values)
    std_dev = _safe_std(gc_values)
    if mean_gc < 20.0 or mean_gc > 80.0:
        warnings.append("Mean GC content is highly atypical.")
    if std_dev > 20.0:
        warnings.append("GC-content variability is unusually high across records.")

    return GCStats(
        mean=mean_gc,
        std_dev=std_dev,
        min_value=min(gc_values),
        max_value=max(gc_values),
        histogram=_build_histogram(gc_values, step=5),
        warnings=warnings,
    )


def compute_length_stats(records: Sequence[AnyRecord]) -> LengthStats:
    """Compute read or sequence length statistics."""
    if not records:
        return LengthStats(
            mean=0.0,
            std_dev=0.0,
            min_value=0,
            max_value=0,
            median=0.0,
            coefficient_of_variation=0.0,
            total_bases=0,
            histogram={},
            warnings=["No records available for length analysis."],
        )

    lengths = [len(record) for record in records]
    mean_length = statistics.mean(lengths)
    std_dev = _safe_std([float(length) for length in lengths])
    warnings: list[str] = []
    if mean_length and (std_dev / mean_length) > 0.5:
        warnings.append("Read lengths are highly variable.")
    if min(lengths) < 10:
        warnings.append("Very short records are present.")

    return LengthStats(
        mean=mean_length,
        std_dev=std_dev,
        min_value=min(lengths),
        max_value=max(lengths),
        median=statistics.median(lengths),
        coefficient_of_variation=(std_dev / mean_length) if mean_length else 0.0,
        total_bases=sum(lengths),
        histogram=_build_histogram(lengths, step=max(1, max(lengths) // 10 or 1)),
        warnings=warnings,
    )


def compute_quality_stats(
    records: Sequence[FastqRecord],
    quality_threshold: float = 20.0,
) -> QualityStats:
    """Compute FASTQ quality-score statistics with Phred encoding detection."""
    if not records:
        return QualityStats(
            mean_per_read=0.0,
            std_dev_per_read=0.0,
            min_avg_quality=0.0,
            max_avg_quality=0.0,
            reads_below_threshold=0,
            reads_below_threshold_pct=0.0,
            per_position_means=[],
            threshold_used=quality_threshold,
            warnings=["No FASTQ records available for quality analysis."],
        )

    acc = StreamingQCAccumulator(
        file_name="<memory>",
        file_type="fastq",
        quality_threshold=quality_threshold,
        reservoir_size=0,
    )
    for rec in records:
        acc.update(rec)
    bundle = acc.finalize(run_screening=False)
    assert bundle.qc_result.quality is not None
    return bundle.qc_result.quality


def compute_n_fraction(records: Sequence[AnyRecord]) -> float:
    """Compute the fraction of bases represented by ``N``."""
    if not records:
        return 0.0
    total_bases = sum(len(record) for record in records)
    if total_bases == 0:
        return 0.0
    ambiguous_bases = sum(record.sequence.upper().count("N") for record in records)
    return ambiguous_bases / total_bases


def run_qc(
    records: Iterable[AnyRecord],
    file_name: str,
    file_type: str,
    quality_threshold: float = 20.0,
) -> QCResult:
    """Run the complete QC metric suite over an iterable of records."""
    bundle = run_qc_streaming(
        records,
        file_name=file_name,
        file_type=file_type,
        quality_threshold=quality_threshold,
    )
    return bundle.qc_result
