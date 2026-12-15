"""Build bundled 21-mer contaminant sketches from NCBI RefSeq reference sequences.

Usage:
    python scripts/build_sketches.py
"""

from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

from autobiopipe.contamination import KMER_SIZE, encode_kmer_set, iter_canonical_kmers

OUTPUT_PATH = (
    Path(__file__).resolve().parent.parent
    / "autobiopipe"
    / "data"
    / "contaminant_sketches.json"
)

EFETCH_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={acc}&rettype=fasta&retmode=text"
)

# Real NCBI RefSeq / GenBank accessions for the five core screening targets.
# Small targets (PhiX, rRNA, vectors) use full 21-mer coverage (stride=1);
# large bacterial chromosomes use deterministic FracMinHash thinning.
TARGET_SPECS = [
    {
        "key": "mycoplasma",
        "display_name": "Mycoplasma",
        "description": (
            "Cell-culture contaminant (M. hyorhinis, M. orale, M. arginini, "
            "M. fermentans, M. hominis, A. laidlawii) found in ~10% of public cell-line studies."
        ),
        "trace_threshold": 0.001,
        "detected_threshold": 0.003,
        "high_threshold": 0.02,
        "is_control_spikein": False,
        "accessions": [
            ("NR_041845.1", 1),   # Mycoplasma hyorhinis 16S rRNA
            ("NR_025958.1", 1),   # Mycoplasma orale 16S rRNA
            ("NR_041743.1", 1),   # Mycoplasma arginini 16S rRNA
            ("NR_044666.1", 1),   # Mycoplasma fermentans 16S rRNA
            ("NR_041881.1", 1),   # Mycoplasma hominis 16S rRNA
            ("NR_074448.1", 1),   # Acholeplasma laidlawii 16S rRNA
            ("NR_076652.1", 1),   # Mycoplasma hyorhinis 23S rRNA
            ("NR_076484.1", 1),   # Acholeplasma laidlawii 23S rRNA
            ("NC_014448.1", 200), # Mycoplasma hyorhinis HUB-1 genome (1/200 FracMinHash)
        ],
    },
    {
        "key": "phix174",
        "display_name": "PhiX174",
        "description": "Illumina sequencing control bacteriophage (NC_001422.1).",
        "trace_threshold": 0.001,
        "detected_threshold": 0.005,
        "high_threshold": 0.05,
        "is_control_spikein": True,
        "accessions": [
            ("NC_001422.1", 1),   # Complete Enterobacteria phage phiX174 genome (5,386 bp)
        ],
    },
    {
        "key": "human_rrna",
        "display_name": "Human rRNA",
        "description": (
            "Human cytoplasmic ribosomal RNA (18S, 28S, 5.8S); elevated levels in RNA-seq "
            "indicate incomplete rRNA depletion or poly-A selection failure."
        ),
        "trace_threshold": 0.005,
        "detected_threshold": 0.02,
        "high_threshold": 0.15,
        "is_control_spikein": False,
        "accessions": [
            ("NR_003286.4", 1),   # Homo sapiens RNA18SN5 (18S rRNA)
            ("NR_003287.4", 1),   # Homo sapiens RNA28SN5 (28S rRNA)
            ("NR_003285.3", 1),   # Homo sapiens RNA5-8SN5 (5.8S rRNA)
        ],
    },
    {
        "key": "ecoli",
        "display_name": "E. coli",
        "description": "Escherichia coli K-12 laboratory/reagent bacterial contaminant.",
        "trace_threshold": 0.002,
        "detected_threshold": 0.01,
        "high_threshold": 0.05,
        "is_control_spikein": False,
        "accessions": [
            ("NR_024570.1", 1),   # E. coli 16S rRNA
            ("NR_076322.1", 1),   # E. coli 23S rRNA
            ("J01636.1", 2),      # E. coli lacZ operon
            ("NC_000913.3", 800), # E. coli K-12 MG1655 chromosome (1/800 FracMinHash)
        ],
    },
    {
        "key": "univec",
        "display_name": "UniVec / Cloning Vectors",
        "description": "Common plasmid and phage cloning vectors (pUC19, pBR322, M13mp18).",
        "trace_threshold": 0.002,
        "detected_threshold": 0.01,
        "high_threshold": 0.05,
        "is_control_spikein": False,
        "accessions": [
            ("L09137.2", 1),      # Cloning vector pUC19 (2,686 bp)
            ("J01749.1", 1),      # Cloning vector pBR322 (4,361 bp)
            ("X02513.1", 2),      # M13mp18 cloning vector (7,249 bp)
        ],
    },
]


def fetch_fasta_sequence(accession: str) -> str:
    """Download a single RefSeq/GenBank FASTA sequence from NCBI E-utilities."""
    url = EFETCH_URL.format(acc=accession)
    req = urllib.request.Request(url, headers={"User-Agent": "autobiopipe-sketch-builder/0.2"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        text = resp.read().decode("utf-8", errors="ignore")
    lines = [line.strip().upper() for line in text.splitlines() if line and not line.startswith(">")]
    return "".join(lines)


def build_all_sketches() -> None:
    """Fetch reference sequences, remove cross-target ambiguous k-mers, and save JSON."""
    raw_sets: dict[str, set[int]] = {}
    used_accessions: dict[str, list[str]] = {}

    for spec in TARGET_SPECS:
        key = spec["key"]
        kmers: set[int] = set()
        accs: list[str] = []
        for acc, mod_divisor in spec["accessions"]:
            print(f"Fetching {key}: {acc} (mod={mod_divisor})...")
            seq = fetch_fasta_sequence(acc)
            if not seq:
                raise RuntimeError(f"Empty sequence returned for {acc}")
            accs.append(acc)
            if mod_divisor == 1:
                kmers.update(iter_canonical_kmers(seq, k=KMER_SIZE))
            else:
                # Deterministic FracMinHash-style thinning via modular hash selection
                for km in iter_canonical_kmers(seq, k=KMER_SIZE):
                    if ((km * 11400714819323198485) >> 16) % mod_divisor == 0:
                        kmers.add(km)
            time.sleep(0.35)  # Respect NCBI E-utilities rate limit
        raw_sets[key] = kmers
        used_accessions[key] = accs
        print(f"  -> {key}: {len(kmers)} raw canonical {KMER_SIZE}-mers")

    # Remove k-mers shared across multiple targets so hits remain target-specific
    kmer_counts: dict[int, int] = {}
    for kset in raw_sets.values():
        for km in kset:
            kmer_counts[km] = kmer_counts.get(km, 0) + 1
    shared = {km for km, cnt in kmer_counts.items() if cnt > 1}
    print(f"Removing {len(shared)} cross-target shared k-mers...")

    targets_out = []
    for spec in TARGET_SPECS:
        key = spec["key"]
        unique_kmers = raw_sets[key] - shared
        encoded = encode_kmer_set(unique_kmers)
        targets_out.append(
            {
                "key": key,
                "display_name": spec["display_name"],
                "description": spec["description"],
                "accessions": used_accessions[key],
                "kmer_count": len(unique_kmers),
                "trace_threshold": spec["trace_threshold"],
                "detected_threshold": spec["detected_threshold"],
                "high_threshold": spec["high_threshold"],
                "is_control_spikein": spec["is_control_spikein"],
                "kmers_b64": encoded,
            }
        )
        print(f"  -> {key}: {len(unique_kmers)} unique k-mers ({len(encoded)} b64 chars)")

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": 1,
        "k": KMER_SIZE,
        "targets": targets_out,
    }
    with OUTPUT_PATH.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
    print(f"Wrote {OUTPUT_PATH} ({OUTPUT_PATH.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    build_all_sketches()
