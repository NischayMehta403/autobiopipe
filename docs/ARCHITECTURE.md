# Architecture

## Pipeline Flow

Single-sample analysis (`autobio run`) runs the following stages:

1. `detect`: format sniffing, gzip handling, and paired-end mate lookup.
2. `parse` + `qc` (single streaming pass): online Welford mean/variance for GC, length, and raw ASCII quality; exact length frequency counters; Phred+33/Phred+64 detection; HyperLogLog duplication estimation; Algorithm R reservoir sampling (default 200k reads); adapter, poly-G, overrepresented prefix, and uniform-noise screening.
3. `forensics`: header parsing (platform, instrument, flowcell, lane, run number), quality binning, bisulfite depletion, 5' positional entropy/bias, read structure, and assay inference.
4. `contamination`: canonical 21-mer rolling-hash lookup against bundled NCBI RefSeq sketches (*Mycoplasma*, PhiX174, human rRNA, *E. coli*, UniVec).
5. `biology`: sequence scale, complexity, homopolymers, GC skew, and ORF/coding heuristics (switched off for short-read FASTQ).
6. `visualization`: GC distribution, length distribution, and per-position quality plots rendered from streaming histograms and profiles.
7. `decision` + `remediation`: registry-driven rules (`QC001`-`QC020`) evaluated against the active assay profile, paired with generated `fastp`/`cutadapt` commands.
8. `report`: Rich terminal summary plus schema-validated JSON (`schema_version = "2.0"`), CSV, and PDF outputs.

## Modules

- `parser.py`: lazy FASTA/FASTQ generators and Phred encoding detection
- `hll.py`: compact HyperLogLog cardinality estimator with exact small-set mode
- `qc.py`: `StreamingQCAccumulator`, `StreamBundle`, and `QCResult`
- `screening.py`: adapter kits, 3' poly-G tails, overrepresented prefixes, random-noise detection
- `forensics.py`: read header parsing, chemistry/binning inference, bisulfite check, assay scoring
- `assays.py`: assay-specific profiles and expected-metric overrides
- `remediation.py`: `fastp` and `cutadapt` fix command synthesis
- `contamination.py` + `data/contaminant_sketches.json`: 21-mer contaminant screening
- `biology.py`: long-sequence ORF/coding and composition heuristics
- `decision.py`: assay-aware rule registry and scoring
- `ml/cohort.py`: modified robust z-score outlier detection, flowcell/lane batch effects, QC drift
- `schema.py`: Draft 2020-12 JSON Schema definitions and payload validator
- `mcp_server.py`: pure-Python stdio JSON-RPC 2.0 MCP server
- `cli.py`: Typer CLI (`run`, `forensics`, `cohort`, `detect`, `report`, `schema`, `mcp`, `version`)
