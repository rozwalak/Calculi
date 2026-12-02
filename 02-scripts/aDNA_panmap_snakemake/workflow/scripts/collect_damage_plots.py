#!/usr/bin/env python3
"""Collect per-sample pyDamage plots with project/sample-prefixed names."""
import argparse
import json
import shutil
from pathlib import Path


IMAGE_SUFFIXES = {".png", ".svg", ".pdf"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", nargs="+", type=Path, required=True)
    parser.add_argument("--status", nargs="+", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if len(args.results) != len(args.status):
        raise ValueError("pyDamage result and status lists must have equal lengths")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for existing in args.output_dir.iterdir():
        if existing.is_file() and existing.suffix.lower() in IMAGE_SUFFIXES:
            existing.unlink()

    for result_path, status_path in zip(args.results, args.status):
        if status_path.exists():
            status = json.loads(status_path.read_text())
            if status.get("state") != "success":
                continue
        sample_dir = result_path.parent
        sample = sample_dir.parent.name
        project = sample_dir.parent.parent.name
        plots_dir = sample_dir / "plots"
        if not plots_dir.is_dir():
            continue
        for plot_path in sorted(plots_dir.rglob("*")):
            if not plot_path.is_file() or plot_path.suffix.lower() not in IMAGE_SUFFIXES:
                continue
            relative_stem = plot_path.relative_to(plots_dir).with_suffix("")
            safe_stem = "_".join(relative_stem.parts)
            destination = args.output_dir / f"{project}_{sample}_{safe_stem}{plot_path.suffix.lower()}"
            shutil.copy2(plot_path, destination)


if __name__ == "__main__":
    main()
