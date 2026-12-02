#!/usr/bin/env python3
"""Collect all per-sample covered-position tables."""
import argparse
import shutil
from pathlib import Path

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--projects-dir", type=Path,
                        help="discover per-sample inputs under this results/projects directory")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    if not args.projects_dir:
        parser.error("--projects-dir is required")
    covered_paths = sorted(
        args.projects_dir.glob("*/*/mapping_statistics/*_covered_positions.tsv"))
    args.output_dir.mkdir(parents=True, exist_ok=True)

    for existing in args.output_dir.glob("*_covered_positions.tsv"):
        existing.unlink()

    copied = 0
    for covered_path in covered_paths:
        if not covered_path.exists() or covered_path.stat().st_size == 0:
            continue
        shutil.copy2(covered_path, args.output_dir / covered_path.name)
        copied += 1
    print(f"Collected {copied} covered-position files from {len(covered_paths)} samples.")


if __name__ == "__main__":
    main()
