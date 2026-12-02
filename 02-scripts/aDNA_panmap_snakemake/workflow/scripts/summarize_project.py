#!/usr/bin/env python3
import argparse
import csv
import json
import math
from pathlib import Path

PYDAMAGE=[f"CtoT-{i}" for i in range(10)]+["predicted_accuracy","pvalue"]
EXPECTED_BREADTH = ["expected_breadth", "breadth_exp_ratio"]


def read_samplesheet(path):
    """Return (FASTQ paths, layout) for each sample in a project manifest."""
    with path.open(newline="") as handle:
        sample = handle.read(4096)
        delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters="\t,").delimiter
        except csv.Error:
            pass
        handle.seek(0)
        rows = csv.DictReader(handle, delimiter=delimiter)
        result = {}
        for row in rows:
            sample_id = (row.get("sample") or "").strip()
            r0 = (row.get("R0") or "").strip()
            r1 = (row.get("R1") or "").strip()
            r2 = (row.get("R2") or "").strip()
            if r1 and r2:
                result[sample_id] = ([Path(r1), Path(r2)], "PAIRED")
            elif r0:
                result[sample_id] = ([Path(r0)], "SINGLE")
            else:
                raise ValueError(f"Sample '{sample_id}' has no valid FASTQ input")
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--stats", nargs="+", type=Path, required=True)
    parser.add_argument("--damage", nargs="+", type=Path, required=True)
    parser.add_argument("--samplesheet", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--status", nargs="+", type=Path, required=True)
    parser.add_argument("--metadata", nargs="+", type=Path, required=True)
    args=parser.parse_args()
    if not(len(args.samples)==len(args.stats)==len(args.damage)==len(args.status)==len(args.metadata)):
        raise ValueError("sample, stats, damage, status, and metadata lists must have equal lengths")

    fastq_info = read_samplesheet(args.samplesheet)
    rows=[]
    fields=[]
    for sample, stats_path, damage_path, status_path, metadata_path in zip(args.samples, args.stats, args.damage, args.status, args.metadata):
        # Failed steps still have deterministic header-only placeholder files.
        # Keep the sample row so project and global summaries account for every
        # manifest entry; unavailable mapping/damage values remain blank.
        if sample not in fastq_info:
            raise ValueError(f"Sample '{sample}' is absent from {args.samplesheet}")
        _fastq_paths, layout = fastq_info[sample]
        metadata = json.loads(metadata_path.read_text()) if metadata_path.exists() and metadata_path.stat().st_size else {}
        n_reads_fastq = metadata.get("n_reads_fastq", "")
        stats_row = {}
        if stats_path.exists() and stats_path.stat().st_size:
            with stats_path.open() as handle:
                stats_row = next(csv.DictReader(handle, delimiter="\t"), {})
        for field in stats_row:
            if field not in ("n_reads_fastq", "relative_abundance", *PYDAMAGE) and field not in fields:
                fields.append(field)
        damage_row={}
        if damage_path.exists() and damage_path.stat().st_size:
            with damage_path.open() as handle:
                damage_row=next(csv.DictReader(handle), {})
        row={"sample":sample, "n_reads_fastq":n_reads_fastq, "library_layout":layout}
        row.update({key: value for key, value in stats_row.items()
                    if key not in ("n_reads_fastq", "relative_abundance")})
        try:
            coverage = float(stats_row["coverage_mean"])
            observed_breadth = float(stats_row["breadth"])
            expected_breadth = 100 * (1 - math.exp(-coverage))
            ratio = observed_breadth / expected_breadth if expected_breadth > 0 else ""
        except (KeyError, TypeError, ValueError, OverflowError):
            expected_breadth, ratio = "", ""
        row.update({"expected_breadth": expected_breadth, "breadth_exp_ratio": ratio})
        n_reads = stats_row.get("n_reads", "")
        row["relative_abundance"] = stats_row.get("relative_abundance", "")
        if row["relative_abundance"] == "":
            row["relative_abundance"] = (
                100 * float(n_reads) / n_reads_fastq if n_reads_fastq and n_reads != "" else ""
            )
        row.update({key:damage_row.get(key, "") for key in PYDAMAGE})
        rows.append(row)

    output_fields=["sample", "n_reads_fastq", "library_layout"]
    for field in fields:
        output_fields.append(field)
        if field == "n_reads":
            output_fields.append("relative_abundance")
    output_fields += EXPECTED_BREADTH + PYDAMAGE
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("w",newline="") as handle:
        writer=csv.DictWriter(handle, fieldnames=output_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
if __name__=="__main__": main()
