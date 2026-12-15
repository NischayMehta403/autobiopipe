"""Assay-specific QC profiles so verdicts account for expected library biology."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class AssayProfile:
    """Expected metric ranges and rule overrides for a sequencing assay."""

    name: str
    display_name: str
    description: str
    expected_dup_max: float
    dup_warning_threshold: float
    dup_explanation: str
    min_read_length: int
    length_cv_max: float
    gc_min: float
    gc_max: float
    min_avg_quality: float = 20.0
    ignore_gc_skew: bool = False
    ignore_length_spread: bool = False
    ignore_overrep_warning: bool = False
    ignore_short_read_penalty: bool = False
    expected_poly_a: bool = False


ASSAY_PROFILES: dict[str, AssayProfile] = {
    "generic": AssayProfile(
        name="generic",
        display_name="Generic Sequence",
        description="Default assay-agnostic thresholds.",
        expected_dup_max=0.20,
        dup_warning_threshold=0.20,
        dup_explanation="Moderate duplication may indicate PCR over-amplification.",
        min_read_length=50,
        length_cv_max=0.25,
        gc_min=35.0,
        gc_max=65.0,
    ),
    "wgs": AssayProfile(
        name="wgs",
        display_name="Whole-Genome Sequencing (WGS)",
        description="Uniform shotgun genomic library with low duplication and balanced cycles.",
        expected_dup_max=0.15,
        dup_warning_threshold=0.20,
        dup_explanation="WGS libraries should have low duplication (<20%); higher rates suggest PCR bottlenecks or low input.",
        min_read_length=75,
        length_cv_max=0.15,
        gc_min=30.0,
        gc_max=65.0,
    ),
    "rnaseq": AssayProfile(
        name="rnaseq",
        display_name="Bulk RNA-seq",
        description="Transcriptome library where high-expression genes naturally drive read duplication and 5' hexamer bias.",
        expected_dup_max=0.80,
        dup_warning_threshold=0.88,
        dup_explanation="High duplication (20-80%) is expected in RNA-seq because highly expressed transcripts produce many identical fragments.",
        min_read_length=50,
        length_cv_max=0.25,
        gc_min=36.0,
        gc_max=62.0,
        expected_poly_a=True,
    ),
    "amplicon": AssayProfile(
        name="amplicon",
        display_name="Amplicon / 16S",
        description="Targeted PCR amplicon library with conserved 5' primers and very high sequence duplication.",
        expected_dup_max=0.98,
        dup_warning_threshold=0.995,
        dup_explanation="Very high duplication and repeated sequences are expected in amplicon/16S libraries because reads amplify the same target locus.",
        min_read_length=50,
        length_cv_max=0.25,
        gc_min=30.0,
        gc_max=70.0,
        ignore_overrep_warning=True,
    ),
    "atac": AssayProfile(
        name="atac",
        display_name="ATAC-seq",
        description="Tn5-tagmented chromatin accessibility library with Nextera adapters and moderate duplication.",
        expected_dup_max=0.55,
        dup_warning_threshold=0.70,
        dup_explanation="Moderate duplication (up to ~55%) is common in ATAC-seq due to open-chromatin enrichment and short nucleosome-free fragments.",
        min_read_length=35,
        length_cv_max=0.25,
        gc_min=35.0,
        gc_max=65.0,
    ),
    "small_rna": AssayProfile(
        name="small_rna",
        display_name="Small RNA / miRNA",
        description="Short 18-35 bp non-coding RNA inserts with frequent 3' adapter readthrough and extreme duplication.",
        expected_dup_max=0.95,
        dup_warning_threshold=0.99,
        dup_explanation="High duplication and short read lengths are expected in small RNA-seq where a few miRNAs dominate the library.",
        min_read_length=16,
        length_cv_max=0.40,
        gc_min=30.0,
        gc_max=70.0,
        ignore_overrep_warning=True,
        ignore_short_read_penalty=True,
    ),
    "scrna": AssayProfile(
        name="scrna",
        display_name="Single-Cell RNA-seq (10x)",
        description="Droplet single-cell library (e.g., 26-28 bp barcode+UMI R1 or poly-A cDNA R2).",
        expected_dup_max=0.90,
        dup_warning_threshold=0.96,
        dup_explanation="High duplication and 26-28 bp R1 lengths are expected for 10x single-cell barcode/UMI reads.",
        min_read_length=24,
        length_cv_max=0.25,
        gc_min=30.0,
        gc_max=68.0,
        ignore_short_read_penalty=True,
        expected_poly_a=True,
    ),
    "bisulfite": AssayProfile(
        name="bisulfite",
        display_name="Bisulfite / Methyl-seq",
        description="Bisulfite-converted DNA where unmethylated cytosines convert to thymines, strongly skewing GC.",
        expected_dup_max=0.40,
        dup_warning_threshold=0.55,
        dup_explanation="Moderate duplication can occur in bisulfite libraries due to reduced sequence complexity and PCR cycles.",
        min_read_length=50,
        length_cv_max=0.25,
        gc_min=15.0,
        gc_max=55.0,
        ignore_gc_skew=True,
    ),
    "long_read": AssayProfile(
        name="long_read",
        display_name="Long-Read Sequencing (ONT / PacBio)",
        description="Long variable-length reads with broader quality and length distributions.",
        expected_dup_max=0.15,
        dup_warning_threshold=0.25,
        dup_explanation="Long-read libraries typically have low exact-sequence duplication.",
        min_read_length=200,
        length_cv_max=2.0,
        gc_min=25.0,
        gc_max=75.0,
        min_avg_quality=10.0,
        ignore_length_spread=True,
    ),
}

SUPPORTED_ASSAYS: tuple[str, ...] = ("auto",) + tuple(ASSAY_PROFILES.keys())


def resolve_assay_profile(
    requested_assay: str,
    inferred_assay: Optional[str] = None,
) -> AssayProfile:
    """Resolve CLI/config assay selection against forensics inference."""
    normalized = requested_assay.strip().lower()
    if normalized == "auto":
        if inferred_assay and inferred_assay in ASSAY_PROFILES:
            return ASSAY_PROFILES[inferred_assay]
        return ASSAY_PROFILES["generic"]
    if normalized not in ASSAY_PROFILES:
        valid = ", ".join(SUPPORTED_ASSAYS)
        raise ValueError(f"Unsupported assay '{requested_assay}'. Choose one of: {valid}")
    return ASSAY_PROFILES[normalized]
