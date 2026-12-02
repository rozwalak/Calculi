#!/usr/bin/env python3
"""Create per-read mapping statistics, coverage, and a combined plot."""
import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pysam
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

FIELDS = "reference reference_length n_reads n_reads_fastq relative_abundance read_length_mean read_length_std read_length_min read_length_max read_length_median mapping_quality_mean edit_distance_mean read_ani_mean read_ani_std read_ani_median coverage_mean bases_covered bases_covered_depth3 bases_covered_depth5 bases_covered_depth10 breadth breadth_depth3 breadth_depth5 breadth_depth10".split()

def avg(values): return statistics.mean(values) if values else ""
def stdev(values): return statistics.stdev(values) if len(values) > 1 else (0 if values else "")
def med(values): return statistics.median(values) if values else ""

def edit_distance_edges(values):
    """Make contiguous integer-centered bins for edit distances."""
    if not values: return None
    return np.arange(min(values) - 0.5, max(values) + 1.5, 1)

def plot_distribution(ax, title, values, bins):
    ax.set_title(title)
    ax.set_ylabel("Reads")
    if not values: return
    ax.hist(values, bins=bins, color="#4472c4", edgecolor="none", linewidth=0)
    mean, median = avg(values), med(values)
    ax.axvline(mean, color="#4d4d4d", linestyle="--", linewidth=1.4,
               label=f"mean {mean:.2f}")
    ax.axvline(median, color="#4d4d4d", linestyle=":", linewidth=1.6,
               label=f"median {median:.2f}")
    ax.legend(fontsize=8, frameon=False)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--fastq", type=Path, nargs="+", required=True)
    parser.add_argument("--read-counts", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--window-size", type=int, default=1000)
    parser.add_argument("--minimum-depth", type=int, default=3)
    parser.add_argument("--annotation", type=Path)
    parser.add_argument("--status", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    if args.status and args.status.exists():
        status = __import__("json").loads(args.status.read_text())
        if status.get("state") != "success":
            fields = FIELDS
            for suffix, header in (("_stats.tsv", fields), ("_read_stats.tsv", ["read_id", "read_length", "edit_distance", "read_ani", "mapping_quality", "reference", "start", "end"]), ("_covered_positions.tsv", ["reference", "position", "depth"])):
                with (args.output_dir / (args.sample + suffix)).open("w") as handle:
                    handle.write("\t".join(header) + "\n")
            for suffix in ("_mapping_stats.png", "_mapping_stats.svg"):
                (args.output_dir / (args.sample + suffix)).touch()
            return

    with pysam.AlignmentFile(args.bam, "rb") as bam:
        ref = bam.references[0] if bam.references else ""
        length = bam.lengths[0] if bam.references else 0
        reads, windows = [], defaultdict(list)
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.reference_name != ref: continue
            nm = read.get_tag("NM") if read.has_tag("NM") else ""
            aligned = sum(n for op, n in (read.cigartuples or []) if op in (0, 7, 8))
            ani = 100 * (1 - nm / aligned) if nm != "" and aligned and 0 <= nm <= aligned else ""
            item = {"read_id": read.query_name, "read_length": read.query_length or 0,
                    "edit_distance": nm, "read_ani": ani, "mapping_quality": read.mapping_quality,
                    "reference": ref, "start": read.reference_start + 1, "end": read.reference_end or ""}
            reads.append(item)
            if ani != "" and read.reference_end:
                first, last = read.reference_start // args.window_size, (read.reference_end - 1) // args.window_size
                for bin_number in range(first, last + 1): windows[bin_number].append(ani)
        depth = np.zeros(length, dtype=np.int32)
        if ref:
            for column in bam.pileup(ref, 0, length, truncate=True, stepper="all", ignore_overlaps=False):
                depth[column.reference_pos] = column.nsegments

    raw = args.output_dir / (args.sample + "_read_stats.tsv")
    raw_fields = list(reads[0]) if reads else ["read_id", "read_length", "edit_distance", "read_ani", "mapping_quality", "reference", "start", "end"]
    with raw.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=raw_fields, delimiter="\t"); writer.writeheader(); writer.writerows(reads)
    cov = args.output_dir / (args.sample + "_covered_positions.tsv")
    with cov.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t"); writer.writerow(["reference", "position", "depth"])
        writer.writerows((ref, i + 1, int(value)) for i, value in enumerate(depth) if value >= args.minimum_depth)

    lengths = [read["read_length"] for read in reads]
    mapping_qualities = [read["mapping_quality"] for read in reads]
    edits = [read["edit_distance"] for read in reads if read["edit_distance"] != ""]
    anis = [read["read_ani"] for read in reads if read["read_ani"] != ""]
    denominator = length or 1
    metadata = json.loads(args.read_counts.read_text())
    n_reads_fastq = int(metadata["n_reads_fastq"])
    relative_abundance = 100 * len(reads) / n_reads_fastq if n_reads_fastq else ""
    output_ref = ref if reads else ""
    output_length = length if reads else ""
    values = [output_ref, output_length, len(reads), n_reads_fastq, relative_abundance,
              avg(lengths), stdev(lengths), min(lengths, default=""),
              max(lengths, default=""), med(lengths), avg(mapping_qualities),
              avg(edits), avg(anis), stdev(anis), med(anis),
              float(depth.sum()) / denominator if length else "",
              int((depth >= 1).sum()), int((depth >= 3).sum()),
              int((depth >= 5).sum()), int((depth >= 10).sum()),
              100 * int((depth >= 1).sum()) / denominator if length else 0,
              100 * int((depth >= 3).sum()) / denominator if length else 0,
              100 * int((depth >= 5).sum()) / denominator if length else 0,
              100 * int((depth >= 10).sum()) / denominator if length else 0]
    row = dict(zip(FIELDS, values))
    with (args.output_dir / (args.sample + "_stats.tsv")).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t"); writer.writeheader(); writer.writerow(row)

    figure = plt.figure(figsize=(14, 8))
    grid = figure.add_gridspec(2, 3, height_ratios=[1, 1.35])
    axes = [figure.add_subplot(grid[0, i]) for i in range(3)]
    plot_distribution(axes[0], "Read length", lengths, bins=30)
    plot_distribution(axes[1], "Edit distance", edits, edit_distance_edges(edits))
    plot_distribution(axes[2], "Read ANI", anis, bins=np.linspace(80, 100, 31))
    axes[2].set_xlim(80, 100)
    axes[0].set_xlabel("Read length (bp)"); axes[1].set_xlabel("Edit distance"); axes[2].set_xlabel("Read ANI (%)")

    coverage_ax = figure.add_subplot(grid[1, :])
    n_bins = (length + args.window_size - 1) // args.window_size
    edges = np.arange(n_bins + 1) * args.window_size + 1
    if n_bins: edges[-1] = length + 1
    coverage = [float(depth[i * args.window_size:min((i + 1) * args.window_size, length)].mean()) if length else 0 for i in range(n_bins)]
    regional_ani = [avg(windows.get(i, [])) for i in range(n_bins)]
    ani_norm = Normalize(vmin=80, vmax=100, clip=True)
    ani_cmap = plt.cm.YlOrRd
    bar_colors = [ani_cmap(ani_norm(value)) if value != "" else "#d9d9d9" for value in regional_ani]
    if n_bins:
        coverage_ax.bar(edges[:-1], coverage, width=np.diff(edges), align="edge", color=bar_colors, edgecolor="none", linewidth=0)
    coverage_ax.set_title(f"{args.sample}: Coverage and read ANI by {args.window_size:,} bp bin")
    coverage_ax.set_xlabel(f"Reference {ref} position (bp)"); coverage_ax.set_ylabel("Read depth"); coverage_ax.margins(x=0)
    max_coverage = max(coverage, default=0)
    coverage_ax.set_ylim(0, max_coverage * 1.3 if max_coverage else 1)
    relative_abundance = (f"{row['relative_abundance']:.2f}%"
                          if row["relative_abundance"] != "" else "NA")
    coverage_ax.text(
        0.01, 0.98,
        f"mapped reads: {row['n_reads']:,}\n"
        f"relative abundance: {relative_abundance}\n"
        f"bases covered: {row['bases_covered']:,}\n"
        f"breadth: {row['breadth']:.2f}%\n"
        f"breadth_depth3: {row['breadth_depth3']:.2f}%",
        transform=coverage_ax.transAxes,
        ha="left", va="top", fontsize=9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#bfbfbf", alpha=0.9),
        zorder=5,
    )
    scalar_map = ScalarMappable(norm=ani_norm, cmap=ani_cmap); scalar_map.set_array([])
    figure.colorbar(scalar_map, ax=coverage_ax, fraction=0.03, pad=0.015, label="Read ANI (%)")
    figure.tight_layout()
    figure.savefig(args.output_dir / (args.sample + "_mapping_stats.png"), dpi=300, bbox_inches="tight")
    figure.savefig(args.output_dir / (args.sample + "_mapping_stats.svg"), bbox_inches="tight")
    plt.close(figure)

if __name__ == "__main__": main()
