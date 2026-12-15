"""Generate ready-to-run fastp and cutadapt preprocessing commands from QC and forensics."""

from __future__ import annotations

import shlex
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from autobiopipe.assays import AssayProfile
from autobiopipe.detect import DetectionResult
from autobiopipe.qc import QCResult


@dataclass
class FixCommand:
    """An actionable shell command tailored to the detected sample issues."""

    tool: str
    reason: str
    command: str

    def as_dict(self) -> dict[str, str]:
        return {
            "tool": self.tool,
            "reason": self.reason,
            "command": self.command,
        }


def _trimmed_output_name(path: Path, suffix: str = "trimmed") -> str:
    """Build a clean output filename preserving .fastq.gz / .fq.gz suffixes."""
    name = path.name
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.lower().endswith(ext):
            stem = name[: -len(ext)]
            return f"{stem}.{suffix}{ext}"
    return f"{path.stem}.{suffix}{path.suffix or '.fastq.gz'}"


def _detect_tail_trim_bases(per_pos_means: list[float], min_quality: float) -> int:
    """Count trailing 3' positions whose mean Phred quality drops below ``min_quality``."""
    if len(per_pos_means) < 15:
        return 0
    trim_count = 0
    for q in reversed(per_pos_means):
        if q < min_quality:
            trim_count += 1
        else:
            break
    # Avoid trimming more than 40% of the read with a static tail cut
    max_allowed = int(len(per_pos_means) * 0.4)
    return min(trim_count, max_allowed)


def generate_fix_commands(
    detection: DetectionResult,
    qc_result: QCResult,
    assay: AssayProfile,
) -> list[FixCommand]:
    """Build exact fastp/cutadapt preprocessing commands from detected issues."""
    if detection.file_type.lower() != "fastq" or qc_result.total_records == 0:
        return []

    screening = qc_result.screening
    forensics = qc_result.forensics
    quality = qc_result.quality

    has_adapter = bool(screening and screening.adapter_fraction >= 0.01)
    adapter_seq = screening.dominant_adapter_sequence if screening else ""
    adapter_kit = screening.dominant_adapter_kit if screening else "none"
    has_poly_g = bool(screening and screening.poly_g_fraction >= 0.02)
    is_two_color = bool(forensics and forensics.chemistry == "2-color")
    has_poly_a = bool(screening and screening.poly_a_fraction >= 0.05)
    is_phred64 = bool(quality and quality.phred_offset == 64)
    low_qual = bool(
        quality
        and (
            quality.mean_per_read < assay.min_avg_quality
            or quality.reads_below_threshold_pct > 10.0
        )
    )
    tail_trim = (
        _detect_tail_trim_bases(quality.per_position_means, assay.min_avg_quality)
        if quality
        else 0
    )

    needs_fix = any(
        [
            has_adapter,
            has_poly_g,
            is_phred64,
            low_qual,
            tail_trim >= 3,
            assay.name == "small_rna" and adapter_kit == "small_rna",
        ]
    )
    if not needs_fix:
        return []

    in_r1 = detection.file_path.name
    out_r1 = _trimmed_output_name(detection.file_path)
    paired_mate: Optional[Path] = detection.paired_mate
    in_r2 = paired_mate.name if paired_mate else None
    out_r2 = _trimmed_output_name(paired_mate) if paired_mate else None

    commands: list[FixCommand] = []
    reasons: list[str] = []

    # 1. fastp command (general-purpose, handles paired-end, Phred+64, poly-G, adapters, quality)
    fastp_parts = ["fastp", "-i", in_r1, "-o", out_r1]
    if in_r2 and out_r2:
        fastp_parts.extend(["-I", in_r2, "-O", out_r2])

    if is_phred64:
        fastp_parts.append("--phred64")
        reasons.append("convert Phred+64 encoding")

    if has_adapter and adapter_seq:
        fastp_parts.extend(["--adapter_sequence", adapter_seq])
        reasons.append(f"trim {adapter_kit} adapter ({screening.adapter_fraction:.1%} of reads)")
    elif has_adapter:
        fastp_parts.append("--detect_adapter_for_pe" if in_r2 else "--adapter_sequence=auto")
        reasons.append("auto-detect and trim adapters")

    if has_poly_g or (is_two_color and screening and screening.poly_g_fraction >= 0.01):
        fastp_parts.append("--trim_poly_g")
        reasons.append(f"remove 2-color poly-G tails ({screening.poly_g_fraction:.1%} of reads)")

    if has_poly_a and assay.expected_poly_a:
        fastp_parts.append("--trim_poly_x")
        reasons.append("trim poly-A/T tails")

    if tail_trim >= 3:
        fastp_parts.extend(["--trim_tail1", str(tail_trim)])
        reasons.append(f"trim {tail_trim} low-quality 3' bases")
    if low_qual:
        q_cut = int(round(assay.min_avg_quality))
        fastp_parts.extend(["--cut_tail", "--cut_mean_quality", str(q_cut)])
        reasons.append(f"quality-trim 3' ends below Q{q_cut}")

    fastp_parts.extend(["--length_required", str(assay.min_read_length)])
    fastp_parts.extend(["--json", f"{detection.file_path.stem}.fastp.json", "--html", f"{detection.file_path.stem}.fastp.html"])

    commands.append(
        FixCommand(
            tool="fastp",
            reason="; ".join(reasons) if reasons else "standard quality and adapter trimming",
            command=" ".join(shlex.quote(part) for part in fastp_parts),
        )
    )

    # 2. cutadapt command (especially preferred for small RNA, amplicon primers, or targeted adapter trimming)
    if has_adapter or assay.name in {"small_rna", "amplicon"} or tail_trim >= 3:
        cut_parts = ["cutadapt"]
        if adapter_seq:
            cut_parts.extend(["-a", adapter_seq])
        elif assay.name == "small_rna":
            cut_parts.extend(["-a", "TGGAATTCTCGGGTGCCAAGG"])
        if has_poly_g:
            cut_parts.extend(["--nextseq-trim", str(int(round(assay.min_avg_quality)))])
        elif low_qual or tail_trim >= 3:
            cut_parts.extend(["-q", str(int(round(assay.min_avg_quality)))])
        if tail_trim >= 3:
            cut_parts.extend(["-u", f"-{tail_trim}"])
        if assay.name == "small_rna":
            cut_parts.extend(["-m", "18", "-M", "35"])
        else:
            cut_parts.extend(["-m", str(assay.min_read_length)])
        if is_phred64:
            cut_parts.append("--quality-base=64")
        cut_parts.extend(["-o", out_r1])
        if in_r2 and out_r2:
            cut_parts.extend(["-p", out_r2, in_r1, in_r2])
        else:
            cut_parts.append(in_r1)

        cut_reason = (
            "small-RNA 3' adapter and insert-size (18-35 bp) filtering"
            if assay.name == "small_rna"
            else "targeted adapter and quality trimming with cutadapt"
        )
        commands.append(
            FixCommand(
                tool="cutadapt",
                reason=cut_reason,
                command=" ".join(shlex.quote(part) for part in cut_parts),
            )
        )

    return commands
