"""Validation harness for AutoBioPipe assay inference against public ENA/SRA runs.

Streams only the first N reads (default 20,000) directly from ENA gzipped FASTQ URLs
without downloading full multi-gigabyte files, then reports accuracy and a confusion matrix.

Usage:
    python scripts/validate_sra.py --manifest manifest.tsv --reads 20000 --out results.json

Manifest TSV format (header required):
    run_accession	expected_assay
    SRR1234567	rnaseq
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Optional

from autobiopipe.forensics import analyze_forensics
from autobiopipe.parser import parse_fastq
from autobiopipe.qc import run_qc_streaming

ENA_API_URL = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport"
    "?accession={acc}&result=read_run&fields=run_accession,fastq_ftp,library_strategy&format=json"
)


def lookup_ena_fastq_url(accession: str) -> Optional[str]:
    """Resolve the first R1 FASTQ HTTPS URL for an SRA/ENA run accession."""
    req = urllib.request.Request(
        ENA_API_URL.format(acc=accession),
        headers={"User-Agent": "autobiopipe-validator/0.2"},
    )
    with urllib.request.urlopen(req, timeout=20) as resp:
        rows = json.loads(resp.read().decode("utf-8"))
    if not rows:
        return None
    ftp_field = str(rows[0].get("fastq_ftp", "")).strip()
    if not ftp_field:
        return None
    first_url = ftp_field.split(";")[0]
    if not first_url.startswith("http"):
        return "https://" + first_url
    return first_url


def fetch_fastq_prefix(url: str, dest: Path, max_reads: int) -> int:
    """Stream the first ``max_reads`` records from a remote .fastq.gz into a local FASTQ."""
    req = urllib.request.Request(url, headers={"User-Agent": "autobiopipe-validator/0.2"})
    written = 0
    with urllib.request.urlopen(req, timeout=30) as raw_resp:
        with gzip.GzipFile(fileobj=raw_resp) as gz_handle:
            with dest.open("wb") as out_handle:
                for _ in range(max_reads):
                    lines = [gz_handle.readline() for _ in range(4)]
                    if not all(lines):
                        break
                    for line in lines:
                        out_handle.write(line)
                    written += 1
    return written


def evaluate_manifest(manifest_path: Path, max_reads: int = 20_000) -> dict[str, object]:
    """Run assay inference over every entry in a TSV manifest and compute accuracy."""
    records: list[dict[str, object]] = []
    confusion: Counter[tuple[str, str]] = Counter()
    correct = 0
    evaluated = 0

    with manifest_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)

    with tempfile.TemporaryDirectory(prefix="autobio-sra-val-") as tmp:
        for row in rows:
            acc = row["run_accession"].strip()
            expected = row["expected_assay"].strip().lower()
            try:
                url = lookup_ena_fastq_url(acc)
                if not url:
                    records.append({"accession": acc, "expected": expected, "error": "no ENA FASTQ URL"})
                    continue
                local_fq = Path(tmp) / f"{acc}.fastq"
                n_reads = fetch_fastq_prefix(url, local_fq, max_reads=max_reads)
                bundle = run_qc_streaming(
                    parse_fastq(local_fq, max_records=max_reads),
                    file_name=local_fq.name,
                    file_type="fastq",
                )
                forensics = analyze_forensics(bundle)
                predicted = forensics.inferred_assay
                match = predicted == expected
                evaluated += 1
                if match:
                    correct += 1
                confusion[(expected, predicted)] += 1
                records.append(
                    {
                        "accession": acc,
                        "expected": expected,
                        "predicted": predicted,
                        "confidence": forensics.assay_confidence,
                        "correct": match,
                        "reads": n_reads,
                        "platform": forensics.platform,
                        "chemistry": forensics.chemistry,
                    }
                )
            except Exception as exc:
                records.append({"accession": acc, "expected": expected, "error": str(exc)})

    accuracy = (correct / evaluated) if evaluated else 0.0
    return {
        "evaluated": evaluated,
        "correct": correct,
        "accuracy": round(accuracy, 4),
        "confusion": {f"{exp}->{pred}": cnt for (exp, pred), cnt in sorted(confusion.items())},
        "runs": records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate AutoBioPipe assay inference on SRA/ENA runs.")
    parser.add_argument("--manifest", type=Path, required=True, help="TSV manifest with run_accession and expected_assay.")
    parser.add_argument("--reads", type=int, default=20_000, help="Reads to stream per run.")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output path.")
    args = parser.parse_args()

    summary = evaluate_manifest(args.manifest, max_reads=args.reads)
    text = json.dumps(summary, indent=2)
    if args.out:
        args.out.write_text(text, encoding="utf-8")
        print(f"Wrote validation summary to {args.out}")
    else:
        print(text)


if __name__ == "__main__":
    main()
