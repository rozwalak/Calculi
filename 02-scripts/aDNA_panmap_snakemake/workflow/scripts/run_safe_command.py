#!/usr/bin/env python3
"""Run a workflow command while preserving the rest of the DAG after failure."""
import argparse
import csv
import fcntl
import json
import os
import shutil
import subprocess
import time
from pathlib import Path


def _lock_append(path, writer):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+", newline="") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        handle.seek(0, os.SEEK_END)
        writer(handle)
        handle.flush()
        os.fsync(handle.fileno())
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _sample_row(samplesheet, sample):
    if not samplesheet or not sample or sample.startswith("__"):
        return None
    with samplesheet.open(newline="") as handle:
        sample_text = handle.read(4096)
        delimiter = "\t" if samplesheet.suffix.lower() == ".tsv" else ","
        try:
            delimiter = csv.Sniffer().sniff(sample_text, delimiters="\t,").delimiter
        except csv.Error:
            pass
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            if (row.get("sample") or "").strip() == sample:
                return row, reader.fieldnames or []
    return None


def _record_error(args, message, returncode):
    now = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    record = {
        "timestamp": now,
        "project": args.project,
        "sample": args.sample,
        "step": args.step,
        "returncode": returncode,
        "message": message,
        "command": args.command,
        "log": str(args.log),
    }
    if args.sample.startswith("__"):
        detail = Path("results") / "projects" / args.project / "logs" / f"{args.step}.error.txt"
    else:
        detail = Path("results") / "projects" / args.project / args.sample / "error.txt"
    _lock_append(detail, lambda handle: handle.write(json.dumps(record, sort_keys=True) + "\n"))

    _archive_corrupted_sample(args)

    global_report = Path("results/errors.txt")
    line = f"{args.project}\t{args.sample}\n"
    def append_report(handle):
        handle.seek(0)
        existing = {item.rstrip("\n") for item in handle}
        if line.rstrip("\n") not in existing:
            handle.write(line)
    _lock_append(global_report, append_report)

    found = _sample_row(args.samplesheet, args.sample)
    if not found:
        return
    row, fields = found
    project_all = Path("results") / "projects" / args.project / f"{args.project}_to_rerun.csv"

    def append_unique(path, row_data, fieldnames):
        def write(handle):
            handle.seek(0)
            existing = list(csv.DictReader(handle))
            key = (row_data.get("sample", ""), tuple(row_data.get(k, "") for k in fieldnames))
            keys = {(r.get("sample", ""), tuple(r.get(k, "") for k in fieldnames)) for r in existing}
            if key in keys:
                return
            handle.seek(0, os.SEEK_END)
            if handle.tell() == 0:
                csv.DictWriter(handle, fieldnames=fieldnames).writeheader()
            csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore").writerow(row_data)
        _lock_append(path, write)

    append_unique(project_all, row, fields)


def _archive_corrupted_sample(args):
    """Put failed sample outputs in corrupted/{sample} without breaking DAG paths."""
    if args.sample.startswith("__"):
        return
    project_dir = Path("results") / "projects" / args.project
    sample_dir = project_dir / args.sample
    if sample_dir.is_symlink():
        return
    if not sample_dir.exists():
        return
    corrupted_dir = project_dir / "corrupted"
    archive_dir = corrupted_dir / args.sample
    corrupted_dir.mkdir(parents=True, exist_ok=True)
    if archive_dir.exists():
        return
    shutil.move(str(sample_dir), str(archive_dir))
    # Workflow rules use the stable results/projects/{project}/{sample} path. Keep it
    # as a compatibility symlink while storing the actual failed sample under
    # the explicit corrupted/ tree.
    sample_dir.symlink_to(Path("corrupted") / args.sample, target_is_directory=True)


def _write_status(path, state, args, returncode=None, message=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({
        "state": state,
        "project": args.project,
        "sample": args.sample,
        "step": args.step,
        "returncode": returncode,
        "message": message,
        "command": args.command,
        "log": str(args.log),
    }, indent=2, sort_keys=True) + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--project", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--step", required=True)
    p.add_argument("--command", required=True)
    p.add_argument("--log", type=Path, required=True)
    p.add_argument("--status", type=Path, required=True)
    p.add_argument("--samplesheet", type=Path)
    p.add_argument("--skip-if-failed", type=Path)
    p.add_argument("--outputs", nargs="*", type=Path, default=[])
    p.add_argument("--output-dirs", nargs="*", type=Path, default=[])
    args = p.parse_args()
    args.log.parent.mkdir(parents=True, exist_ok=True)
    args.status.parent.mkdir(parents=True, exist_ok=True)
    for directory in args.output_dirs:
        directory.mkdir(parents=True, exist_ok=True)

    if args.skip_if_failed and args.skip_if_failed.exists():
        try:
            upstream = json.loads(args.skip_if_failed.read_text())
        except (OSError, json.JSONDecodeError):
            upstream = {"state": "failed"}
        if upstream.get("state") != "success":
            args.log.write_text(f"Skipped because upstream step failed: {args.skip_if_failed}\n")
            for output in args.outputs:
                output.parent.mkdir(parents=True, exist_ok=True)
                output.touch()
            _write_status(args.status, "skipped", args)
            return 0

    try:
        with args.log.open("w") as log:
            completed = subprocess.run(args.command, shell=True, stdout=log, stderr=subprocess.STDOUT)
        missing = [str(path) for path in args.outputs if not path.exists()]
        if completed.returncode == 0 and not missing:
            _write_status(args.status, "success", args, 0)
            return 0
        message = f"command exited with code {completed.returncode}"
        if missing:
            message += "; missing outputs: " + ", ".join(missing)
        _record_error(args, message, completed.returncode)
        for output in args.outputs:
            output.parent.mkdir(parents=True, exist_ok=True)
            output.touch()
        _write_status(args.status, "failed", args, completed.returncode, message)
        return 0
    except Exception as exc:  # record infrastructure failures too
        message = f"exception while running command: {exc!r}"
        _record_error(args, message, None)
        for output in args.outputs:
            output.parent.mkdir(parents=True, exist_ok=True)
            output.touch()
        _write_status(args.status, "failed", args, None, message)
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
