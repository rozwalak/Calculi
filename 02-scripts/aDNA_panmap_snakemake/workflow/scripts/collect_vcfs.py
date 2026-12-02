#!/usr/bin/env python3
"""Collect successful per-sample compressed VCFs into one directory."""
import argparse
import json
import shutil
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", nargs="+", type=Path, required=True)
    parser.add_argument("--status", nargs="+", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if len(args.vcf) != len(args.status):
        raise ValueError("VCF and status lists must have equal lengths")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for existing in args.output_dir.glob("*.vcf.gz"):
        existing.unlink()

    for vcf_path, status_path in zip(args.vcf, args.status):
        if status_path.exists():
            status = json.loads(status_path.read_text())
            if status.get("state") != "success":
                continue
        if not vcf_path.is_file() or vcf_path.stat().st_size == 0:
            continue
        sample = vcf_path.parents[1].name
        project = vcf_path.parents[2].name
        destination = args.output_dir / f"{project}_{sample}.vcf.gz"
        shutil.copy2(vcf_path, destination)


if __name__ == "__main__":
    main()
