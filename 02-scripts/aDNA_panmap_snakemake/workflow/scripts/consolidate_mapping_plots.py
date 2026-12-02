#!/usr/bin/env python3
"""Collect plots for samples represented in all_consensus_breadth50_depth3."""
import argparse
import csv
import shutil
from pathlib import Path

from Bio import SeqIO


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--projects-dir", type=Path,
                        help="discover per-sample inputs under this results/projects directory")
    parser.add_argument("--stats", nargs="+", type=Path)
    parser.add_argument("--png", nargs="+", type=Path)
    parser.add_argument("--svg", nargs="+", type=Path)
    parser.add_argument("--consensus", type=Path)
    parser.add_argument("--all-plots", action="store_true",
                         help="collect every successful sample plot instead of breadth-filtered consensus members")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--status", nargs="+", type=Path)
    args = parser.parse_args()

    if args.projects_dir:
        if any(value is not None for value in (args.stats, args.png, args.svg, args.status)):
            parser.error("--projects-dir cannot be combined with explicit file lists")
        png_paths = sorted(
            args.projects_dir.glob("*/*/mapping_statistics/*_mapping_stats.png"))
        stats_paths = [path.parent / f"{path.parent.parent.name}_stats.tsv"
                       for path in png_paths]
        svg_paths = [path.with_suffix(".svg") for path in png_paths]
        status_paths = [None] * len(png_paths)
    else:
        if not all(value is not None for value in (args.stats, args.png, args.svg)):
            parser.error("provide --projects-dir or all of --stats, --png, and --svg")
        if not (len(args.stats) == len(args.png) == len(args.svg)):
            raise ValueError("stats, png, and svg lists must have equal lengths")
        stats_paths, png_paths, svg_paths = args.stats, args.png, args.svg
        status_paths = args.status or [None] * len(stats_paths)

    if not args.all_plots and args.consensus is None:
        parser.error("--consensus is required unless --all-plots is set")
    members = ({record.id.split()[0] for record in SeqIO.parse(args.consensus, "fasta")}
               if not args.all_plots else set())
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for existing in args.output_dir.iterdir():
        if existing.is_file() and existing.suffix in {".png", ".svg"}:
            existing.unlink()

    copied = 0
    for stats_path, png_path, svg_path, status_path in zip(
            stats_paths, png_paths, svg_paths, status_paths):
        if status_path and status_path.exists():
            import json
            if json.loads(status_path.read_text()).get("state") != "success":
                continue
        if not png_path.exists() or not svg_path.exists() or png_path.stat().st_size == 0 or svg_path.stat().st_size == 0:
            continue
        project = png_path.parents[2].name
        sample = png_path.parents[1].name
        member = f"{project}_{sample}"
        if args.all_plots:
            passes = True
        else:
            try:
                with stats_path.open(newline="") as handle:
                    row = next(csv.DictReader(handle, delimiter="\t"))
                consensus_id = f"{sample}_consensus"
                passes = consensus_id in members and float(row.get("breadth_depth3", "nan")) > 50
            except (OSError, StopIteration, ValueError):
                passes = False
        if passes:
            destination_stem = args.output_dir / f"{member}_mapping_stats"
            shutil.copy2(png_path, destination_stem.with_suffix(".png"))
            shutil.copy2(svg_path, destination_stem.with_suffix(".svg"))
            copied += 1
    print(f"Collected plots for {copied} samples from {len(png_paths)} available PNGs.")


if __name__ == "__main__":
    main()
