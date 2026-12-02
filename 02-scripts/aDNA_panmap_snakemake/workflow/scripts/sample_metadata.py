#!/usr/bin/env python3
"""Compute persistent metadata for one sample's FASTQ inputs."""
import argparse
import gzip
import json
from pathlib import Path


def count_fastq_reads(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    line_count = 0
    last_byte = b""
    with opener(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            line_count += chunk.count(b"\n")
            last_byte = chunk[-1:]
    if last_byte and last_byte != b"\n":
        line_count += 1
    if line_count % 4:
        raise ValueError(f"FASTQ file has an incomplete record: {path}")
    return line_count // 4


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fastq", nargs="+", type=Path, required=True)
    parser.add_argument("--library-type", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    counts = {str(path): count_fastq_reads(path) for path in args.fastq}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
        "fastq": counts,
        "n_reads_fastq": sum(counts.values()),
        "library_type": args.library_type,
    }, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
