"""AutoBioPipe public package interface."""

from autobiopipe._version import __version__
from autobiopipe.assays import ASSAY_PROFILES, AssayProfile, resolve_assay_profile
from autobiopipe.config import (
    AutoBioPipeConfig,
    BiologyConfig,
    PipelineConfig,
    QCConfig,
    VisualizationConfig,
    load_config,
)
from autobiopipe.contamination import ContaminationSummary, screen_contamination
from autobiopipe.forensics import LibraryForensics, analyze_forensics
from autobiopipe.ml.cohort import CohortReport, run_cohort
from autobiopipe.pipeline import PipelineResult, run_pipeline
from autobiopipe.schema import COHORT_JSON_SCHEMA, REPORT_JSON_SCHEMA, get_schema

__all__ = [
    "ASSAY_PROFILES",
    "AssayProfile",
    "AutoBioPipeConfig",
    "BiologyConfig",
    "COHORT_JSON_SCHEMA",
    "CohortReport",
    "ContaminationSummary",
    "LibraryForensics",
    "PipelineConfig",
    "PipelineResult",
    "QCConfig",
    "REPORT_JSON_SCHEMA",
    "VisualizationConfig",
    "__version__",
    "analyze_forensics",
    "get_schema",
    "load_config",
    "resolve_assay_profile",
    "run_cohort",
    "run_pipeline",
    "screen_contamination",
]
