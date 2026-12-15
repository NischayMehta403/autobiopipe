"""Benchmark AutoBioPipe streaming throughput and memory usage on 200k synthetic reads.

Usage:
    python scripts/benchmark.py --reads 200000 --length 150
"""

from __future__ import annotations

import argparse
import random
import tempfile
import time
import tracemalloc
from pathlib import Path

from autobiopipe.pipeline import run_pipeline


def generate_fastq(path: Path, n_reads: int, read_len: int, seed: int = 7) -> None:
    """Write a synthetic FASTQ file with realistic NovaSeq headers and binned qualities."""
    rng = random.Random(seed)
    alphabet = "ACGT"
    qual_line = "F" * read_len
    # Mix some motifs so generation is quick while avoiding pure uniform noise
    pool = ["".join(rng.choices(alphabet, k=read_len)) for _ in range(2_000)]
    with path.open("w", encoding="utf-8") as handle:
        for i in range(n_reads):
            seq = pool[i % len(pool)] if i % 4 == 0 else "".join(rng.choices(alphabet, k=read_len))
            handle.write(f"@A00123:45:HFC12345:1:1101:{1000 + (i % 9000)}:{2000 + (i // 9000)} 1:N:0:ATCG\n")
            handle.write(seq + "\n+\n" + qual_line + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark AutoBioPipe streaming QC performance.")
    parser.add_argument("--reads", type=int, default=200_000, help="Number of reads to generate.")
    parser.add_argument("--length", type=int, default=150, help="Read length in bp.")
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="autobio-bench-") as tmp:
        fq = Path(tmp) / "bench.fastq"
        out_dir = Path(tmp) / "out"
        t_gen = time.perf_counter()
        generate_fastq(fq, args.reads, args.length)
        gen_elapsed = time.perf_counter() - t_gen
        print(f"Generated {args.reads:,} x {args.length} bp FASTQ ({fq.stat().st_size / 1e6:.1f} MB) in {gen_elapsed:.2f}s")

        tracemalloc.start()
        t0 = time.perf_counter()
        result = run_pipeline(fq, output_dir=out_dir, write_reports=False, print_report=False)
        elapsed = time.perf_counter() - t0
        _, peak_bytes = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        reads_per_sec = args.reads / elapsed if elapsed > 0 else 0.0
        print(f"Elapsed: {elapsed:.2f}s ({reads_per_sec:,.0f} reads/s)")
        print(f"Peak Python memory: {peak_bytes / (1024 * 1024):.1f} MB")
        print(f"Stage timings: { {k: round(v, 3) for k, v in result.stage_timings.items()} }")
        print(f"Verdict: {result.decision.overall_status} | Assay: {result.decision.assay_profile}")


if __name__ == "__main__":
    main()
