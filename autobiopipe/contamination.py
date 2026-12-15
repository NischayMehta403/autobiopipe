"""Canonical 21-mer contamination screening against bundled reference sketches."""

from __future__ import annotations

import base64
import json
import struct
import zlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

from autobiopipe.parser import AnyRecord

KMER_SIZE = 21
_KMER_MASK = (1 << (2 * KMER_SIZE)) - 1
_BASE_TO_BITS = {
    ord("A"): 0,
    ord("a"): 0,
    ord("C"): 1,
    ord("c"): 1,
    ord("G"): 2,
    ord("g"): 2,
    ord("T"): 3,
    ord("t"): 3,
}
_COMP_BITS = (3, 2, 1, 0)

DEFAULT_SKETCH_PATH = Path(__file__).resolve().parent / "data" / "contaminant_sketches.json"


def iter_canonical_kmers(sequence: str, k: int = KMER_SIZE, step: int = 1) -> Iterable[int]:
    """Yield 2-bit encoded canonical k-mers from a DNA sequence in O(L) time.

    Skips windows containing N or non-ACGT symbols.
    """
    if len(sequence) < k:
        return
    mask = (1 << (2 * k)) - 1
    rev_shift = 2 * (k - 1)
    fwd = 0
    rev = 0
    valid_run = 0
    emitted_index = 0
    base_map = _BASE_TO_BITS
    comp = _COMP_BITS

    for byte in sequence.encode("ascii", errors="ignore"):
        bits = base_map.get(byte)
        if bits is None:
            fwd = 0
            rev = 0
            valid_run = 0
            continue
        fwd = ((fwd << 2) | bits) & mask
        rev = (rev >> 2) | (comp[bits] << rev_shift)
        valid_run += 1
        if valid_run >= k:
            if step == 1 or (emitted_index % step == 0):
                yield fwd if fwd < rev else rev
            emitted_index += 1


def encode_kmer_set(kmers: Iterable[int]) -> str:
    """Pack sorted canonical k-mer integers into a compact zlib+base64 string."""
    sorted_kmers = sorted(set(kmers))
    if not sorted_kmers:
        return ""
    raw = struct.pack(f"<{len(sorted_kmers)}Q", *sorted_kmers)
    compressed = zlib.compress(raw, level=9)
    return base64.b64encode(compressed).decode("ascii")


def decode_kmer_set(encoded: str) -> frozenset[int]:
    """Unpack a zlib+base64 string back into a frozenset of 64-bit k-mer ints."""
    if not encoded:
        return frozenset()
    raw = zlib.decompress(base64.b64decode(encoded.encode("ascii")))
    count = len(raw) // 8
    return frozenset(struct.unpack(f"<{count}Q", raw))


@dataclass
class ContaminantHit:
    """Screening result for one reference contaminant target."""

    target: str
    display_name: str
    matched_reads: int
    matched_fraction: float
    unique_kmers_hit: int
    sketch_size: int
    status: str  # clean | trace | detected | high
    note: str


@dataclass
class ContaminationSummary:
    """Aggregated contamination screening results across bundled targets."""

    kmer_size: int
    reads_screened: int
    targets: list[ContaminantHit] = field(default_factory=list)
    detected_targets: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class _TargetSketch:
    key: str
    display_name: str
    description: str
    kmers: frozenset[int]
    trace_threshold: float
    detected_threshold: float
    high_threshold: float
    is_control_spikein: bool = False


_SKETCH_CACHE: dict[Path, tuple[int, list[_TargetSketch]]] = {}


def load_sketches(sketch_path: Optional[Path] = None) -> tuple[int, list[_TargetSketch]]:
    """Load and cache bundled k-mer sketches."""
    path = Path(sketch_path or DEFAULT_SKETCH_PATH).resolve()
    cached = _SKETCH_CACHE.get(path)
    if cached is not None:
        return cached
    if not path.exists():
        return KMER_SIZE, []

    with path.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)

    k = int(payload.get("k", KMER_SIZE))
    targets: list[_TargetSketch] = []
    for entry in payload.get("targets", []):
        kmers = decode_kmer_set(str(entry.get("kmers_b64", "")))
        targets.append(
            _TargetSketch(
                key=str(entry["key"]),
                display_name=str(entry["display_name"]),
                description=str(entry.get("description", "")),
                kmers=kmers,
                trace_threshold=float(entry.get("trace_threshold", 0.001)),
                detected_threshold=float(entry.get("detected_threshold", 0.005)),
                high_threshold=float(entry.get("high_threshold", 0.05)),
                is_control_spikein=bool(entry.get("is_control_spikein", False)),
            )
        )
    _SKETCH_CACHE[path] = (k, targets)
    return k, targets


def screen_contamination(
    records: Sequence[AnyRecord],
    max_reads: int = 10_000,
    sketch_path: Optional[Path] = None,
) -> ContaminationSummary:
    """Screen sampled reads against bundled k-mer sketches for major contaminants."""
    k, targets = load_sketches(sketch_path)
    sample = records[:max_reads]
    n_screened = len(sample)

    if n_screened == 0 or not targets:
        return ContaminationSummary(kmer_size=k, reads_screened=n_screened)

    # Build a combined union index for fast early rejection on clean reads
    union_kmers: set[int] = set()
    for target in targets:
        union_kmers.update(target.kmers)

    matched_reads: dict[str, int] = {t.key: 0 for t in targets}
    unique_hits: dict[str, set[int]] = {t.key: set() for t in targets}

    for record in sample:
        seq = record.sequence
        if len(seq) < k:
            continue
        # Stride by 2 on standard short reads (still ~65 k-mers per 150 bp read)
        step = 1 if len(seq) <= 60 else (2 if len(seq) <= 300 else 4)
        hit_kmers = [km for km in iter_canonical_kmers(seq, k=k, step=step) if km in union_kmers]
        if not hit_kmers:
            continue
        for target in targets:
            t_hits = [km for km in hit_kmers if km in target.kmers]
            if t_hits:
                matched_reads[target.key] += 1
                unique_hits[target.key].update(t_hits)

    hits: list[ContaminantHit] = []
    detected_names: list[str] = []
    warnings: list[str] = []

    for target in targets:
        count = matched_reads[target.key]
        frac = count / n_screened
        uniq = len(unique_hits[target.key])

        # Require at least 2 distinct k-mer hits when screening larger datasets to avoid single-kmer flukes
        min_unique = 2 if n_screened >= 20 else 1
        if count == 0 or uniq < min_unique:
            status = "clean"
            note = "No significant k-mer matches detected."
        elif frac >= target.high_threshold:
            status = "high"
            note = f"High {target.display_name} signal ({frac:.2%} of screened reads). {target.description}"
        elif frac >= target.detected_threshold:
            status = "detected"
            if target.is_control_spikein and frac < 0.05:
                note = (
                    f"{target.display_name} spike-in detected ({frac:.2%}); common Illumina "
                    "sequencing control, filter before assembly."
                )
            else:
                note = f"{target.display_name} contamination detected ({frac:.2%} of reads). {target.description}"
        elif frac >= target.trace_threshold:
            status = "trace"
            note = f"Trace {target.display_name} matches ({frac:.2%}, {uniq} distinct k-mers)."
        else:
            status = "clean"
            note = f"Below trace threshold ({count} read hits)."

        if status in {"detected", "high"}:
            detected_names.append(target.key)
            if not (target.is_control_spikein and status == "detected" and frac < 0.05):
                warnings.append(note)

        hits.append(
            ContaminantHit(
                target=target.key,
                display_name=target.display_name,
                matched_reads=count,
                matched_fraction=round(frac, 6),
                unique_kmers_hit=uniq,
                sketch_size=len(target.kmers),
                status=status,
                note=note,
            )
        )

    return ContaminationSummary(
        kmer_size=k,
        reads_screened=n_screened,
        targets=hits,
        detected_targets=detected_names,
        warnings=warnings,
    )
