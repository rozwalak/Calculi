#!/usr/bin/env python3
import argparse,csv,subprocess,sys
from pathlib import Path
COLS=["reference"]+[f"CtoT-{i}" for i in range(10)]+["predicted_accuracy","pvalue"]


def mapped_read_count(bam):
    """Return the number of mapped alignment records in a BAM file."""
    result = subprocess.run(
        ["samtools", "view", "-c", "-F", "4", str(bam)],
        check=True,
        capture_output=True,
        text=True,
    )
    return int(result.stdout.strip() or 0)


def write_empty_result(path):
    with path.open("w", newline="") as handle:
        csv.DictWriter(handle, fieldnames=COLS).writeheader()


def main():
 p=argparse.ArgumentParser(); p.add_argument("--bam",type=Path,required=True); p.add_argument("--outdir",type=Path,required=True); p.add_argument("--threads",type=int,default=2); a=p.parse_args(); a.outdir.mkdir(parents=True,exist_ok=True)
 result=a.outdir/"pydamage_results.csv"
 if mapped_read_count(a.bam) == 0:
  print("No reads mapped to the reference; skipping pydamage analysis.")
  write_empty_result(result)
  return
 code=subprocess.run(["pydamage","--outdir",str(a.outdir),"analyze","--process",str(a.threads),"--plot","--force",str(a.bam)],stdout=sys.stdout,stderr=subprocess.STDOUT).returncode
 if not result.exists():
  write_empty_result(result)
 if code: raise SystemExit(code)
if __name__=="__main__": main()
