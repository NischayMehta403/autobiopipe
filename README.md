# AutoBioPipe

[![Tests](https://github.com/NischayMehta403/autobiopipe/actions/workflows/test.yml/badge.svg)](https://github.com/NischayMehta403/autobiopipe/actions/workflows/test.yml)
[![Python](https://img.shields.io/badge/python-3.9%2B-1f6feb.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-0f766e.svg)](LICENSE)

AutoBioPipe is a FASTA/FASTQ QC tool that works out what your library actually is, evaluates it against expectations for that assay, checks for common contaminants, and prints the trimming command to fix what it finds.

Standard QC tools judge every file against one generic baseline, so RNA-seq routinely fails duplication and amplicon data fails nearly every check. AutoBioPipe infers sequencing chemistry, quality encoding, adapters, read structure, and likely assay directly from raw reads, then scores the dataset in that context.

## What It Does

- **Single-pass streaming QC**: online Welford statistics, HyperLogLog duplication estimation, and bounded Algorithm R reservoir sampling (200k reads by default) so memory stays flat on multi-million-read FASTQ files.
- **Library forensics**: infers Phred+33 vs Phred+64/Solexa+64 encoding, 2-color vs 4-color chemistry, binned vs continuous quality scores, platform/flowcell/lane metadata from read headers, adapter kit (TruSeq, Nextera, small RNA), read structure (including 26/28 bp 10x barcode+UMI Read 1), bisulfite C/G depletion, and likely assay (`wgs`, `rnaseq`, `amplicon`, `atac`, `small_rna`, `scrna`, `bisulfite`, `long_read`).
- **Assay-aware verdicts**: pass `--assay rnaseq` (or let `--assay auto` use forensics). Expected biology (such as 60% duplication in RNA-seq, conserved 5' primers in 16S/amplicon, or C depletion in bisulfite libraries) is reported as `INFO` with an explanation instead of `FAIL`.
- **Actionable fix commands**: emits copy-pasteable `fastp` and `cutadapt` commands using the detected adapters, `--phred64`, `--trim_poly_g`, `--trim_poly_x`, paired-end mate paths, and 3' quality trim coordinates.
- **Contamination screening**: bundled canonical 21-mer sketches built from NCBI RefSeq sequences for *Mycoplasma* (6 common cell-culture species), PhiX174, human rRNA (18S/28S/5.8S), *E. coli*, and UniVec cloning vectors.
- **Sequence screening**: adapter contamination, 2-color poly-G 3' tails, overrepresented sequence prefixes, and uniform random/synthetic noise rejection.
- **Cohort mode**: `autobio cohort` flags outlier samples across a run using modified robust z-scores (median/MAD), detects flowcell/lane batch effects from headers, and tracks monotonic QC drift across runs.
- **Strict JSON Schema & MCP server**: Draft 2020-12 JSON Schema (`autobio schema`) and a stdio Model Context Protocol server (`autobio mcp`) for automated bioinformatics pipelines.

## Installation

```bash
git clone https://github.com/NischayMehta403/autobiopipe.git
cd autobiopipe
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

For development:

```bash
pip install -e ".[dev]"
```

## Quick Start

Run QC with automatic assay inference:

```bash
autobio run reads_R1.fastq.gz --output-dir results
```

Specify an assay profile explicitly:

```bash
autobio run reads_R1.fastq.gz --assay rnaseq --output-dir results
```

Inspect library forensics only (fast preview):

```bash
autobio forensics reads_R1.fastq.gz
autobio forensics reads_R1.fastq.gz --json
```

Compare a batch of samples for outliers, flowcell/lane batch effects, and QC drift:

```bash
autobio cohort runs/*.fastq.gz --output-dir cohort_results
```

`autobio cohort` also accepts previously generated `*_report.json` files.

Print the strict JSON Schema or start the stdio MCP server:

```bash
autobio schema --kind report
autobio mcp
```

Other utilities:

```bash
autobio detect examples/sample.fastq
autobio report results/sample.fastq_report.json
autobio version
```

## CLI Summary

| Command | Purpose | Exit Codes |
| :--- | :--- | :--- |
| `autobio run <file> [--assay ...] [-o DIR] [-c TOML]` | Full streaming QC, forensics, contamination, verdict, fix commands, reports, plots | `0` PASS/WARNING, `1` error, `2` FAIL |
| `autobio forensics <file> [-n READS] [--json]` | Infer platform, chemistry, encoding, adapters, structure, and assay | `0` ok, `1` error |
| `autobio cohort <files...> [-o DIR] [-z 3.5]` | Outlier detection (MAD z-scores), batch effects, and QC drift | `0` clean, `1` error, `2` outliers found |
| `autobio detect <file>` | Detect file format, compression, and paired-end mate | `0` ok, `1` error |
| `autobio report <report.json>` | Render a saved JSON report in the terminal | `0` ok, `1` error |
| `autobio schema [--kind report\|cohort]` | Print Draft 2020-12 JSON Schema | `0` ok, `1` error |
| `autobio mcp` | Run stdio JSON-RPC MCP server (`autobio_run`, `autobio_forensics`, `autobio_cohort`, `autobio_schema`) | stdio lifecycle |

## Decision Rules

Rules `QC001` through `QC020` cover:

- `QC001`: low average read quality (Phred+33/+64 aware, assay-adjusted for long reads)
- `QC002` / `QC006`: GC bounds and extreme GC (with bisulfite context)
- `QC003` / `QC009` / `QC010`: read length floor, CV, range ratio, and variance (relaxed for long reads)
- `QC004`: elevated ambiguous `N` base fraction
- `QC005`: small dataset warning
- `QC007` / `QC008`: low complexity and homopolymer runs
- `QC011` / `QC012`: coding potential and ORF presence (applied to contigs/transcripts/FASTA, disabled for short-read FASTQ)
- `QC013`: suspiciously short sequences (disabled for `small_rna` and `scrna`)
- `QC014`: HLL duplication rate (assay-aware expectations for RNA-seq, amplicon, ATAC, small RNA, scRNA)
- `QC015`: GC skew imbalance (exempts bisulfite)
- `QC016`: sequencing adapter contamination (TruSeq, Nextera, small RNA)
- `QC017`: 2-color chemistry 3' poly-G tails
- `QC018`: overrepresented sequence prefixes
- `QC019`: 21-mer contamination screening (*Mycoplasma*, PhiX174, human rRNA, *E. coli*, UniVec)
- `QC020`: uniform random / synthetic noise rejection

## Configuration

See [examples/config.toml](examples/config.toml) and [examples/config_strict.toml](examples/config_strict.toml).

```toml
[qc]
min_avg_quality = 20.0
adapter_warning_threshold = 0.05
poly_g_warning_threshold = 0.05

[pipeline]
assay = "auto"
reservoir_size = 200000
output_dir = "results"
```

## Benchmarks & Validation Scripts

- [scripts/benchmark.py](scripts/benchmark.py): measures streaming throughput and peak memory on synthetic 200k-read FASTQ inputs.
- [scripts/build_sketches.py](scripts/build_sketches.py): rebuilds [autobiopipe/data/contaminant_sketches.json](autobiopipe/data/contaminant_sketches.json) from NCBI RefSeq accessions.
- [scripts/validate_sra.py](scripts/validate_sra.py): streams read prefixes from ENA/SRA accessions in a TSV manifest to benchmark assay inference accuracy.

## Verification

Run the test suite locally:

```bash
pytest
```

CI runs across Python 3.10, 3.11, 3.12, and 3.13 with branch coverage enforced at 90% in [.github/workflows/test.yml](.github/workflows/test.yml).

## Author

AutoBioPipe is maintained by [NischayMehta403](https://github.com/NischayMehta403).

## License

MIT License. See [LICENSE](LICENSE).
