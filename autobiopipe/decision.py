"""Assay-aware rule-based decision engine for AutoBioPipe."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from enum import Enum
from typing import Callable, Optional

from autobiopipe.assays import AssayProfile, resolve_assay_profile
from autobiopipe.config import AutoBioPipeConfig
from autobiopipe.qc import QCResult
from autobiopipe.remediation import FixCommand

logger = logging.getLogger(__name__)


class Severity(str, Enum):
    """Severity assigned to a QC finding."""

    INFO = "INFO"
    WARNING = "WARNING"
    CRITICAL = "CRITICAL"

    @property
    def weight(self) -> int:
        """Return the weight associated with a severity level."""
        return {"INFO": 1, "WARNING": 2, "CRITICAL": 3}[self.value]


@dataclass
class Finding:
    """A single rule evaluation result."""

    rule_id: str
    severity: Severity
    metric: str
    message: str
    recommendation: str
    value: Optional[float] = None
    threshold: Optional[float] = None
    possible_cause: str = ""
    next_step: str = ""
    validation_method: str = ""
    expected_for_assay: bool = False

    def as_dict(self) -> dict[str, object]:
        """Serialize the finding to a JSON-friendly dictionary."""
        return {
            "rule_id": self.rule_id,
            "severity": self.severity.value,
            "metric": self.metric,
            "message": self.message,
            "recommendation": self.recommendation,
            "value": self.value,
            "threshold": self.threshold,
            "possible_cause": self.possible_cause,
            "next_step": self.next_step,
            "validation_method": self.validation_method,
            "expected_for_assay": self.expected_for_assay,
        }


@dataclass
class DecisionReport:
    """Aggregated findings, assay verdict, and remediation commands for a QC run."""

    findings: list[Finding] = field(default_factory=list)
    overall_status: str = "PASS"
    summary: str = ""
    total_score: int = 0
    assay_profile: str = "generic"
    assay_display_name: str = "Generic Sequence"
    fix_commands: list[FixCommand] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        """Serialize the report to a JSON-friendly dictionary."""
        return {
            "overall_status": self.overall_status,
            "summary": self.summary,
            "total_score": self.total_score,
            "assay_profile": self.assay_profile,
            "assay_display_name": self.assay_display_name,
            "findings": [finding.as_dict() for finding in self.findings],
            "fix_commands": [cmd.as_dict() for cmd in self.fix_commands],
        }


RuleFn = Callable[[QCResult, AutoBioPipeConfig], list[Finding]]
RULE_REGISTRY: list[tuple[str, RuleFn]] = []


def register_rule(rule_id: str) -> Callable[[RuleFn], RuleFn]:
    """Register a decision rule function by QC identifier."""

    def decorator(rule: RuleFn) -> RuleFn:
        RULE_REGISTRY.append((rule_id, rule))
        return rule

    return decorator


def _biology_required(qc_result: QCResult) -> bool:
    return qc_result.biology is not None


def _assay_for(qc_result: QCResult, config: AutoBioPipeConfig) -> AssayProfile:
    if qc_result.assay_used and qc_result.assay_used != "generic":
        return resolve_assay_profile(qc_result.assay_used)
    inferred = qc_result.forensics.inferred_assay if qc_result.forensics else None
    return resolve_assay_profile(config.pipeline.assay, inferred_assay=inferred)


@register_rule("QC001")
def qc001_low_quality(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC001: Detect low average FASTQ quality."""
    if qc_result.quality is None:
        return []
    assay = _assay_for(qc_result, config)
    threshold = (
        assay.min_avg_quality
        if assay.name == "long_read" and config.qc.min_avg_quality == 20.0
        else config.qc.min_avg_quality
    )
    observed = qc_result.quality.mean_per_read
    if observed < threshold:
        return [
            Finding(
                rule_id="QC001",
                severity=Severity.CRITICAL,
                metric="mean_quality",
                message=(
                    f"Average read quality is {observed:.2f} ({qc_result.quality.phred_encoding}), "
                    f"below the minimum of {threshold:.2f} for {assay.display_name}."
                ),
                recommendation="Low quality may indicate sequencing deterioration or adapter contamination. Trim or filter low-quality reads before downstream analysis.",
                value=observed,
                threshold=threshold,
                possible_cause="Sequencing chemistry decay, poor basecalling, or wrong quality expectations.",
                next_step="Run the suggested fastp/cutadapt quality trimming command and rerun QC.",
                validation_method="Inspect the per-position quality profile before and after trimming.",
            )
        ]
    return []


@register_rule("QC002")
def qc002_gc_content(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC002: Detect GC-content anomalies relative to assay expectations."""
    assay = _assay_for(qc_result, config)
    gc_mean = qc_result.gc.mean
    gc_min = assay.gc_min if assay.name != "generic" else config.qc.gc_content_min
    gc_max = assay.gc_max if assay.name != "generic" else config.qc.gc_content_max

    if gc_mean < gc_min:
        return [
            Finding(
                rule_id="QC002",
                severity=Severity.WARNING,
                metric="gc_content",
                message=(
                    f"Mean GC content is {gc_mean:.2f}%, below the lower bound "
                    f"of {gc_min:.2f}% for {assay.display_name}."
                ),
                recommendation="Low GC content may indicate AT-rich contamination, bisulfite conversion, or organism mismatch.",
                value=gc_mean,
                threshold=gc_min,
                possible_cause="AT-rich contamination, amplification bias, or unexpected organism origin.",
                next_step="Compare the sample against an expected reference or check contamination hits.",
                validation_method="Review alignment or k-mer taxonomy against a known reference set.",
            )
        ]
    if gc_mean > gc_max:
        return [
            Finding(
                rule_id="QC002",
                severity=Severity.WARNING,
                metric="gc_content",
                message=(
                    f"Mean GC content is {gc_mean:.2f}%, above the upper bound "
                    f"of {gc_max:.2f}% for {assay.display_name}."
                ),
                recommendation="Elevated GC content may reflect high-GC contamination, poly-G tails, or PCR bias.",
                value=gc_mean,
                threshold=gc_max,
                possible_cause="High-GC organism background, poly-G tails, or library-prep skew.",
                next_step="Cross-check expected GC distribution and poly-G tail metrics.",
                validation_method="Compare with a reference genome or taxonomic profiling output.",
            )
        ]
    return []


@register_rule("QC003")
def qc003_length_consistency(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC003: Detect inconsistent or too-short reads."""
    assay = _assay_for(qc_result, config)
    findings: list[Finding] = []
    cv = qc_result.length.coefficient_of_variation
    cv_limit = assay.length_cv_max if assay.name != "generic" else config.qc.length_cv_threshold
    if not assay.ignore_length_spread and cv > cv_limit:
        findings.append(
            Finding(
                rule_id="QC003",
                severity=Severity.WARNING,
                metric="length_cv",
                message=(
                    f"Read-length coefficient of variation is {cv:.3f}, above the threshold "
                    f"of {cv_limit:.3f} for {assay.display_name}."
                ),
                recommendation="Length inconsistency may indicate mixed library types or aggressive trimming. Review the distribution before mapping.",
                value=cv,
                threshold=cv_limit,
                possible_cause="Mixed inserts, trimming artifacts, or corrupted input.",
                next_step="Inspect the length histogram and consider length-based filtering.",
                validation_method="Review the generated length distribution plot.",
            )
        )
    min_len_limit = assay.min_read_length if assay.name != "generic" else config.qc.min_read_length
    if qc_result.length.min_value < min_len_limit:
        findings.append(
            Finding(
                rule_id="QC003",
                severity=Severity.WARNING,
                metric="min_read_length",
                message=(
                    f"Shortest record length is {qc_result.length.min_value}, below the minimum "
                    f"of {min_len_limit} for {assay.display_name}."
                ),
                recommendation="Very short sequences may map nonspecifically. Filter short reads prior to downstream analysis.",
                value=float(qc_result.length.min_value),
                threshold=float(min_len_limit),
                possible_cause="Aggressive trimming, partial records, or fragmented assemblies.",
                next_step="Apply a minimum-length filter with fastp/cutadapt and rerun QC.",
                validation_method="Check read-length summaries before and after filtering.",
            )
        )
    return findings


@register_rule("QC004")
def qc004_n_fraction(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC004: Detect elevated ambiguous-base fraction."""
    n_fraction = qc_result.n_fraction
    if n_fraction >= config.qc.n_fraction_critical_threshold:
        return [
            Finding(
                rule_id="QC004",
                severity=Severity.CRITICAL,
                metric="n_fraction",
                message=(
                    f"Ambiguous base fraction is {n_fraction:.2%}, exceeding the configured "
                    f"critical threshold of {config.qc.n_fraction_critical_threshold:.2%}."
                ),
                recommendation="High N content can invalidate downstream interpretation. Investigate basecalling or masked assembly regions.",
                value=n_fraction,
                threshold=config.qc.n_fraction_critical_threshold,
                possible_cause="Low-confidence basecalling, assembly gaps, or poor coverage.",
                next_step="Filter low-confidence sequences or re-evaluate the source data.",
                validation_method="Inspect base-level quality or assembly coverage tracks.",
            )
        ]
    if n_fraction >= config.qc.n_fraction_warning_threshold:
        return [
            Finding(
                rule_id="QC004",
                severity=Severity.WARNING,
                metric="n_fraction",
                message=(
                    f"Ambiguous base fraction is {n_fraction:.2%}, exceeding the configured "
                    f"warning threshold of {config.qc.n_fraction_warning_threshold:.2%}."
                ),
                recommendation="Moderate N content warrants review before variant calling or assembly.",
                value=n_fraction,
                threshold=config.qc.n_fraction_warning_threshold,
                possible_cause="Coverage gaps, low-confidence positions, or masked reference segments.",
                next_step="Assess whether ambiguous positions can be filtered or masked.",
                validation_method="Inspect ambiguous base locations in a viewer or downstream summary.",
            )
        ]
    return []


@register_rule("QC005")
def qc005_small_dataset(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC005: Warn when the dataset is very small."""
    if not config.qc.enable_small_dataset_warning:
        return []
    if qc_result.total_records < config.qc.small_dataset_threshold:
        return [
            Finding(
                rule_id="QC005",
                severity=Severity.WARNING,
                metric="total_records",
                message=(
                    f"Dataset contains {qc_result.total_records} records, below the configured "
                    f"small-dataset threshold of {config.qc.small_dataset_threshold}."
                ),
                recommendation="Small datasets can give unstable summary statistics. Interpret the run cautiously or gather more data.",
                value=float(qc_result.total_records),
                threshold=float(config.qc.small_dataset_threshold),
                possible_cause="Limited sequencing depth or a test/demo dataset.",
                next_step="If this is real data, confirm the expected sequencing yield.",
                validation_method="Compare the record count to project expectations or sequencing logs.",
            )
        ]
    return []


@register_rule("QC006")
def qc006_extreme_gc_content(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC006: Flag extreme GC content (with bisulfite context)."""
    assay = _assay_for(qc_result, config)
    gc_mean = qc_result.gc.mean
    if assay.name == "bisulfite" and gc_mean < config.biology.gc_extreme_low:
        return [
            Finding(
                rule_id="QC006",
                severity=Severity.INFO,
                metric="extreme_gc_content",
                message=(
                    f"GC content is {gc_mean:.2f}%, which is expected for {assay.display_name} "
                    "due to unmethylated C-to-T bisulfite conversion."
                ),
                recommendation="Use a bisulfite-aware aligner (Bismark, bwa-meth, bwameth).",
                value=gc_mean,
                threshold=config.biology.gc_extreme_low,
                expected_for_assay=True,
            )
        ]
    if gc_mean < config.biology.gc_extreme_low or gc_mean > config.biology.gc_extreme_high:
        threshold = (
            config.biology.gc_extreme_low
            if gc_mean < config.biology.gc_extreme_low
            else config.biology.gc_extreme_high
        )
        return [
            Finding(
                rule_id="QC006",
                severity=Severity.CRITICAL,
                metric="extreme_gc_content",
                message=(
                    f"GC content of {gc_mean:.2f}% falls outside the extreme threshold band "
                    f"({config.biology.gc_extreme_low:.2f}-{config.biology.gc_extreme_high:.2f}%)."
                ),
                recommendation="Extreme GC content can distort amplification and mapping. Confirm organism identity and compare with expected GC content.",
                value=gc_mean,
                threshold=threshold,
                possible_cause="Strong taxonomic mismatch, contamination, or biased enrichment.",
                next_step="Validate taxonomy or reference identity before proceeding.",
                validation_method="Compare GC distribution against a trusted reference or control sample.",
            )
        ]
    return []


@register_rule("QC007")
def qc007_low_complexity_sequence(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC007: Flag low-complexity sequence content."""
    if not _biology_required(qc_result):
        return []
    observed = qc_result.biology.low_complexity_fraction
    if observed > config.biology.low_complexity_fraction_threshold:
        return [
            Finding(
                rule_id="QC007",
                severity=Severity.WARNING,
                metric="low_complexity_fraction",
                message=(
                    f"Low-complexity records represent {observed:.2%} of the dataset, above the "
                    f"configured threshold of {config.biology.low_complexity_fraction_threshold:.2%}."
                ),
                recommendation="Low-complexity sequence can drive spurious alignments. Consider masking or filtering.",
                value=observed,
                threshold=config.biology.low_complexity_fraction_threshold,
                possible_cause="Simple repeats, microsatellites, poly-G/poly-A tails, or adapter dimers.",
                next_step="Inspect repetitive content and apply complexity filtering if needed.",
                validation_method="Review sequence complexity metrics or repeat-content analysis.",
            )
        ]
    return []


@register_rule("QC008")
def qc008_homopolymer_runs(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC008: Flag excessive homopolymer runs."""
    if not _biology_required(qc_result):
        return []
    observed = qc_result.biology.homopolymer_fraction
    if observed > config.biology.homopolymer_fraction_threshold:
        return [
            Finding(
                rule_id="QC008",
                severity=Severity.WARNING,
                metric="homopolymer_fraction",
                message=(
                    f"Homopolymer-rich records represent {observed:.2%} of the dataset, above the "
                    f"configured threshold of {config.biology.homopolymer_fraction_threshold:.2%}."
                ),
                recommendation="Homopolymers can be error-prone for some platforms. Validate whether they are poly-A/T tails, poly-G artifacts, or repeats.",
                value=observed,
                threshold=config.biology.homopolymer_fraction_threshold,
                possible_cause="Platform-specific indel error, poly-A/T tails, or 2-color poly-G tails.",
                next_step="Inspect representative sequences and trim platform artifacts if necessary.",
                validation_method="Compare affected regions against reference or known transcript structure.",
            )
        ]
    return []


@register_rule("QC009")
def qc009_abnormal_length_distribution(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC009: Flag abnormally wide length ranges."""
    assay = _assay_for(qc_result, config)
    if assay.ignore_length_spread:
        return []
    if qc_result.length.min_value == 0 or qc_result.total_records < 2:
        return []
    observed = qc_result.length.max_value / qc_result.length.min_value
    if observed > config.biology.abnormal_length_ratio_threshold:
        return [
            Finding(
                rule_id="QC009",
                severity=Severity.WARNING,
                metric="length_range_ratio",
                message=(
                    f"Length range ratio is {observed:.2f}, above the configured threshold of "
                    f"{config.biology.abnormal_length_ratio_threshold:.2f}."
                ),
                recommendation="A very wide length spread can indicate mixed inputs or partial fragments. Review before assembly or quantification.",
                value=observed,
                threshold=config.biology.abnormal_length_ratio_threshold,
                possible_cause="Mixed library populations, partial transcripts, or fragmented assemblies.",
                next_step="Inspect the length histogram for multimodality or strong tails.",
                validation_method="Review the saved length distribution plot.",
            )
        ]
    return []


@register_rule("QC010")
def qc010_high_variance_in_read_length(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC010: Flag large standard deviation in sequence length."""
    assay = _assay_for(qc_result, config)
    if assay.ignore_length_spread:
        return []
    observed = qc_result.length.std_dev
    if observed > config.biology.length_std_dev_threshold:
        return [
            Finding(
                rule_id="QC010",
                severity=Severity.WARNING,
                metric="length_std_dev",
                message=(
                    f"Length standard deviation is {observed:.2f}, above the configured threshold "
                    f"of {config.biology.length_std_dev_threshold:.2f}."
                ),
                recommendation="High length variance can complicate mapping and abundance estimation. Consider stratifying or filtering by size.",
                value=observed,
                threshold=config.biology.length_std_dev_threshold,
                possible_cause="Mixed fragments, inconsistent trimming, or biological heterogeneity.",
                next_step="Check whether the dataset should be partitioned by expected insert size.",
                validation_method="Inspect the spread in the length distribution plot.",
            )
        ]
    return []


@register_rule("QC011")
def qc011_coding_potential_anomaly(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC011: Flag unexpectedly low coding potential (disabled for short reads)."""
    if not _biology_required(qc_result) or not qc_result.biology.coding_applicable:
        return []
    observed = qc_result.biology.coding_potential_score
    if observed < config.biology.coding_potential_warning_threshold:
        return [
            Finding(
                rule_id="QC011",
                severity=Severity.WARNING,
                metric="coding_potential_score",
                message=(
                    f"Mean coding potential score is {observed:.2f}, below the configured threshold "
                    f"of {config.biology.coding_potential_warning_threshold:.2f}."
                ),
                recommendation="Low coding potential may indicate non-coding sequence, contamination, or fragmented ORFs.",
                value=observed,
                threshold=config.biology.coding_potential_warning_threshold,
                possible_cause="Non-coding sequence enrichment, assembly fragmentation, or off-target material.",
                next_step="Compare against expected transcript or coding reference content.",
                validation_method="Run ORF prediction or annotation against a trusted gene set.",
            )
        ]
    return []


@register_rule("QC012")
def qc012_orf_absence_warning(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC012: Flag absence of detectable ORFs (disabled for short reads)."""
    if not _biology_required(qc_result) or not qc_result.biology.coding_applicable:
        return []
    observed = qc_result.biology.orf_presence_fraction
    if observed < config.biology.orf_presence_warning_threshold:
        return [
            Finding(
                rule_id="QC012",
                severity=Severity.WARNING,
                metric="orf_presence_fraction",
                message=(
                    f"Only {observed:.2%} of records contain detectable ORFs, below the configured "
                    f"threshold of {config.biology.orf_presence_warning_threshold:.2%}."
                ),
                recommendation="Sparse ORF signal may be appropriate for non-coding data, but it is suspicious for expected coding sequence.",
                value=observed,
                threshold=config.biology.orf_presence_warning_threshold,
                possible_cause="Non-coding molecules, assembly fragmentation, or poor sequence completeness.",
                next_step="Confirm whether the experiment targets coding or non-coding molecules.",
                validation_method="Compare against annotation or dedicated ORF-calling tools.",
            )
        ]
    return []


@register_rule("QC013")
def qc013_suspiciously_short_sequences(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC013: Flag a large fraction of very short sequences (assay-aware)."""
    if not _biology_required(qc_result):
        return []
    assay = _assay_for(qc_result, config)
    if assay.ignore_short_read_penalty:
        return []
    observed = qc_result.biology.short_sequence_fraction
    if observed > config.biology.short_sequence_fraction_threshold:
        return [
            Finding(
                rule_id="QC013",
                severity=Severity.WARNING,
                metric="short_sequence_fraction",
                message=(
                    f"{observed:.2%} of records are shorter than "
                    f"{config.biology.short_sequence_length_threshold} bp, above the configured "
                    f"threshold of {config.biology.short_sequence_fraction_threshold:.2%}."
                ),
                recommendation="An excess of short sequences can reduce mapping specificity. Filter short records if they are not biologically expected.",
                value=observed,
                threshold=config.biology.short_sequence_fraction_threshold,
                possible_cause="Aggressive trimming, degraded input, or fragmented assemblies.",
                next_step="Inspect whether short sequences are expected for the assay type.",
                validation_method="Review length statistics and compare against protocol expectations.",
            )
        ]
    return []


@register_rule("QC014")
def qc014_sequence_duplication_detection(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC014: Assay-aware sequence duplication assessment."""
    observed = (
        qc_result.biology.duplicate_fraction
        if _biology_required(qc_result)
        else qc_result.duplicate_fraction
    )
    if qc_result.total_records < 2:
        return []

    assay = _assay_for(qc_result, config)
    warn_thresh = (
        assay.dup_warning_threshold
        if assay.name != "generic"
        else config.biology.duplicate_fraction_warning_threshold
    )

    if observed > warn_thresh:
        return [
            Finding(
                rule_id="QC014",
                severity=Severity.WARNING,
                metric="duplicate_fraction",
                message=(
                    f"Duplicate sequence fraction is {observed:.2%}, above the {assay.display_name} "
                    f"threshold of {warn_thresh:.2%}."
                ),
                recommendation="High duplication can indicate PCR bottlenecks or low library complexity. Review library complexity or UMI collapse.",
                value=observed,
                threshold=warn_thresh,
                possible_cause="PCR overamplification, low input biomass, or small targeted panels.",
                next_step="Check duplication rate after UMI collapse or alignment-based marking.",
                validation_method="Compare duplicate rates before and after deduplication.",
            )
        ]

    # When duplication is elevated (>20%) but expected for this assay, explain why instead of failing
    if assay.name != "generic" and observed > 0.20 and observed <= assay.expected_dup_max:
        return [
            Finding(
                rule_id="QC014",
                severity=Severity.INFO,
                metric="duplicate_fraction",
                message=(
                    f"Duplicate sequence fraction is {observed:.2%}, which is expected for "
                    f"{assay.display_name}."
                ),
                recommendation=assay.dup_explanation,
                value=observed,
                threshold=warn_thresh,
                expected_for_assay=True,
            )
        ]
    return []


@register_rule("QC015")
def qc015_gc_skew_imbalance(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC015: Flag GC skew imbalance (with bisulfite exemption)."""
    if not _biology_required(qc_result):
        return []
    assay = _assay_for(qc_result, config)
    observed = qc_result.biology.gc_skew_mean_abs
    if assay.ignore_gc_skew:
        if observed >= config.biology.gc_skew_warning_threshold:
            return [
                Finding(
                    rule_id="QC015",
                    severity=Severity.INFO,
                    metric="gc_skew_mean_abs",
                    message=(
                        f"Mean absolute GC skew is {observed:.2f}, expected for {assay.display_name} "
                        "due to bisulfite conversion."
                    ),
                    recommendation="No action needed for GC skew in bisulfite libraries.",
                    value=observed,
                    threshold=config.biology.gc_skew_warning_threshold,
                    expected_for_assay=True,
                )
            ]
        return []

    if observed >= config.biology.gc_skew_critical_threshold:
        severity = Severity.CRITICAL
        threshold = config.biology.gc_skew_critical_threshold
    elif observed >= config.biology.gc_skew_warning_threshold:
        severity = Severity.WARNING
        threshold = config.biology.gc_skew_warning_threshold
    else:
        return []
    return [
        Finding(
            rule_id="QC015",
            severity=severity,
            metric="gc_skew_mean_abs",
            message=(
                f"Mean absolute GC skew is {observed:.2f}, above the configured threshold "
                f"of {threshold:.2f}."
            ),
            recommendation="Strong GC skew may reflect strand bias, bisulfite conversion, or unusual composition.",
            value=observed,
            threshold=threshold,
            possible_cause="Replication-associated strand bias, bisulfite conversion, or poly-G tails.",
            next_step="Compare against known GC skew profiles or check if the library is bisulfite-treated.",
            validation_method="Inspect strand-aware composition plots or reference annotations.",
        )
    ]


@register_rule("QC016")
def qc016_adapter_contamination(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC016: Flag sequencing adapter readthrough."""
    screening = qc_result.screening
    if screening is None or screening.adapter_fraction < config.qc.adapter_warning_threshold:
        return []

    assay = _assay_for(qc_result, config)
    observed = screening.adapter_fraction
    kit = screening.dominant_adapter_kit

    if assay.name == "small_rna" and kit == "small_rna":
        return [
            Finding(
                rule_id="QC016",
                severity=Severity.INFO,
                metric="adapter_fraction",
                message=(
                    f"Small-RNA 3' adapter detected in {observed:.2%} of reads; expected for "
                    "short miRNA inserts sequenced past ~22 bp."
                ),
                recommendation="Trim the 3' small-RNA adapter with the suggested cutadapt command before mapping.",
                value=observed,
                threshold=config.qc.adapter_warning_threshold,
                next_step="Run the generated cutadapt command to recover 18-35 bp inserts.",
                expected_for_assay=True,
            )
        ]

    if observed >= config.qc.adapter_critical_threshold:
        severity = Severity.CRITICAL
        threshold = config.qc.adapter_critical_threshold
    else:
        severity = Severity.WARNING
        threshold = config.qc.adapter_warning_threshold

    return [
        Finding(
            rule_id="QC016",
            severity=severity,
            metric="adapter_fraction",
            message=(
                f"Sequencing adapter ({kit}) detected in {observed:.2%} of reads, above the "
                f"threshold of {threshold:.2%}."
            ),
            recommendation="Trim residual adapters before alignment or quantification.",
            value=observed,
            threshold=threshold,
            possible_cause="Short insert fragments causing readthrough into 3' adapters, or adapter dimers.",
            next_step="Run the suggested fastp or cutadapt trimming command.",
            validation_method="Re-run QC on trimmed FASTQ and verify adapter rate drops below 1%.",
        )
    ]


@register_rule("QC017")
def qc017_poly_g_tails(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC017: Flag 2-color chemistry 3' poly-G tails."""
    screening = qc_result.screening
    if screening is None or screening.poly_g_fraction < config.qc.poly_g_warning_threshold:
        return []

    observed = screening.poly_g_fraction
    if observed >= config.qc.poly_g_critical_threshold:
        severity = Severity.CRITICAL
        threshold = config.qc.poly_g_critical_threshold
    else:
        severity = Severity.WARNING
        threshold = config.qc.poly_g_warning_threshold

    return [
        Finding(
            rule_id="QC017",
            severity=severity,
            metric="poly_g_fraction",
            message=(
                f"Poly-G 3' tails detected in {observed:.2%} of reads "
                f"(mean tail {screening.mean_poly_g_tail_length:.1f} bp)."
            ),
            recommendation="Poly-G tails are a dark-cycle artifact on 2-color Illumina platforms (NovaSeq/NextSeq). Trim with fastp --trim_poly_g.",
            value=observed,
            threshold=threshold,
            possible_cause="2-color chemistry no-signal dark cycles past short insert ends.",
            next_step="Run fastp with --trim_poly_g (see generated fix command).",
            validation_method="Confirm poly-G rate and 3' G-fraction drop after trimming.",
        )
    ]


@register_rule("QC018")
def qc018_overrepresented_sequences(
    qc_result: QCResult,
    config: AutoBioPipeConfig,
) -> list[Finding]:
    """QC018: Flag dominant overrepresented sequences."""
    screening = qc_result.screening
    if screening is None or not screening.overrepresented_sequences:
        return []

    top = screening.overrepresented_sequences[0]
    if top.fraction < config.qc.overrepresented_warning_threshold:
        return []

    assay = _assay_for(qc_result, config)
    if assay.ignore_overrep_warning:
        return [
            Finding(
                rule_id="QC018",
                severity=Severity.INFO,
                metric="overrepresented_fraction",
                message=(
                    f"Top sequence prefix accounts for {top.fraction:.2%} of reads "
                    f"({top.possible_source}); expected for {assay.display_name}."
                ),
                recommendation="Repeated dominant sequences are normal for amplicon/small-RNA libraries unless they are adapters or dimers.",
                value=top.fraction,
                threshold=config.qc.overrepresented_warning_threshold,
                expected_for_assay=True,
            )
        ]

    severity = (
        Severity.CRITICAL
        if top.fraction >= config.qc.overrepresented_critical_threshold
        else Severity.WARNING
    )
    threshold = (
        config.qc.overrepresented_critical_threshold
        if severity == Severity.CRITICAL
        else config.qc.overrepresented_warning_threshold
    )
    return [
        Finding(
            rule_id="QC018",
            severity=severity,
            metric="overrepresented_fraction",
            message=(
                f"Overrepresented sequence makes up {top.fraction:.2%} of reads "
                f"(possible source: {top.possible_source})."
            ),
            recommendation="Check whether this sequence is an adapter dimer, rRNA, primer, or contaminant before proceeding.",
            value=top.fraction,
            threshold=threshold,
            possible_cause=top.possible_source,
            next_step="Trim adapters/poly-G or BLAST the top overrepresented sequence.",
            validation_method="Inspect the overrepresented sequence list in the JSON report.",
        )
    ]


@register_rule("QC019")
def qc019_contamination(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC019: Flag contaminant k-mer matches (Mycoplasma, PhiX, rRNA, E. coli, UniVec)."""
    contamination = qc_result.contamination
    if contamination is None:
        return []

    findings: list[Finding] = []
    for hit in contamination.targets:
        if hit.status not in {"detected", "high"}:
            continue
        if hit.target == "phix174" and hit.status == "detected" and hit.matched_fraction < 0.05:
            findings.append(
                Finding(
                    rule_id="QC019",
                    severity=Severity.INFO,
                    metric=f"contamination_{hit.target}",
                    message=hit.note,
                    recommendation="Low-level PhiX is a standard Illumina control spike-in; remove PhiX reads prior to de novo assembly.",
                    value=hit.matched_fraction,
                    threshold=0.05,
                    expected_for_assay=True,
                )
            )
            continue

        severity = Severity.CRITICAL if hit.status == "high" else Severity.WARNING
        findings.append(
            Finding(
                rule_id="QC019",
                severity=severity,
                metric=f"contamination_{hit.target}",
                message=hit.note,
                recommendation=(
                    f"Screen or filter {hit.display_name} reads before downstream analysis, "
                    "and verify sample/culture provenance."
                ),
                value=hit.matched_fraction,
                possible_cause=f"{hit.display_name} nucleic acid present in library.",
                next_step=f"Confirm {hit.display_name} reads by alignment/Kraken2 and filter or re-prep if needed.",
                validation_method="Align a subset of reads against the reference contaminant genome.",
            )
        )
    return findings


@register_rule("QC020")
def qc020_random_synthetic_noise(qc_result: QCResult, config: AutoBioPipeConfig) -> list[Finding]:
    """QC020: Reject uniformly random synthetic A/C/G/T noise."""
    screening = qc_result.screening
    if screening is None or not screening.is_likely_random_noise:
        return []

    return [
        Finding(
            rule_id="QC020",
            severity=Severity.CRITICAL,
            metric="random_sequence_score",
            message=(
                f"Reads appear uniformly random/synthetic (score={screening.random_sequence_score:.2f}, "
                f"3-mer entropy={screening.trinucleotide_entropy_norm:.4f}, "
                f"max dinucleotide deviation={screening.max_dinucleotide_deviation:.4f})."
            ),
            recommendation="This file lacks biological dinucleotide/k-mer structure and resembles random or corrupted basecalls.",
            value=screening.random_sequence_score,
            threshold=0.80,
            possible_cause="Synthetic benchmark file, corrupted basecalling, or unindexed noise.",
            next_step="Verify the input FASTQ source before running biological pipelines.",
            validation_method="Inspect sample reads and check alignment rate to the expected reference.",
        )
    ]


class DecisionEngine:
    """Evaluate registered QC rules and derive an assay-aware final status."""

    def __init__(self, config: AutoBioPipeConfig) -> None:
        self.config = config

    def evaluate(
        self,
        qc_result: QCResult,
        fix_commands: Optional[list[FixCommand]] = None,
    ) -> DecisionReport:
        """Evaluate all registered rules and return an assay-aware DecisionReport."""
        assay = _assay_for(qc_result, self.config)
        findings: list[Finding] = []
        for rule_id, rule in RULE_REGISTRY:
            logger.debug("Running decision rule %s (%s)", rule.__name__, rule_id)
            findings.extend(rule(qc_result, self.config))

        # Expected-for-assay informational notes do not penalize the QC score
        total_score = sum(
            0 if finding.expected_for_assay else finding.severity.weight
            for finding in findings
        )
        has_critical = any(finding.severity == Severity.CRITICAL for finding in findings)
        has_warning = any(finding.severity == Severity.WARNING for finding in findings)

        if has_critical or total_score >= 8:
            overall_status = "FAIL"
            summary = f"Critical QC issues detected under {assay.display_name} profile (score={total_score})."
        elif has_warning or total_score >= 3:
            overall_status = "WARNING"
            summary = f"QC completed with warnings under {assay.display_name} profile (score={total_score})."
        else:
            overall_status = "PASS"
            summary = f"QC metrics fit the {assay.display_name} profile (score={total_score})."

        return DecisionReport(
            findings=findings,
            overall_status=overall_status,
            summary=summary,
            total_score=total_score,
            assay_profile=assay.name,
            assay_display_name=assay.display_name,
            fix_commands=list(fix_commands or []),
        )
