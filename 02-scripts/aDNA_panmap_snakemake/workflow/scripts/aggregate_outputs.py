#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path
from Bio import SeqIO

PYDAMAGE = [f"CtoT-{i}" for i in range(10)] + ["predicted_accuracy", "pvalue"]
EXPECTED_BREADTH = ["expected_breadth", "breadth_exp_ratio"]


def main():
 p=argparse.ArgumentParser(); sub=p.add_subparsers(dest="mode",required=True)
 s=sub.add_parser("summaries"); s.add_argument("--inputs",nargs="+",type=Path); s.add_argument("--output",type=Path)
 c=sub.add_parser("consensus"); c.add_argument("--stats",nargs="+",type=Path); c.add_argument("--consensus",nargs="+",type=Path); c.add_argument("--status",nargs="+",type=Path); c.add_argument("--threshold",type=float); c.add_argument("--column",required=True); c.add_argument("--output",type=Path)
 f=sub.add_parser("fasta"); f.add_argument("--inputs",nargs="+",type=Path); f.add_argument("--output",type=Path); a=p.parse_args(); a.output.parent.mkdir(parents=True,exist_ok=True)
 if a.mode=="summaries":
  rows=[]; fields=[]
  for path in a.inputs:
   if not path.exists() or path.stat().st_size == 0: continue
   project=path.parent.name
   with path.open() as h:
    r=csv.DictReader(h,delimiter="\t")
    source_fields = r.fieldnames or []
    for field in source_fields:
     if field != "project" and field not in fields: fields.append(field)
    rows.extend(dict(row,project=project) for row in r)
  # Project summaries can have different schemas, especially when one
  # project has only failed/empty mapping statistics.  Build the union first,
  # then enforce the stable contract: expected breadth metrics follow
  # breadth_depth10 and precede the pydamage columns.
  all_fields = list(fields)
  ordered_fields = EXPECTED_BREADTH + PYDAMAGE
  fields = [field for field in all_fields if field not in ordered_fields]
  fields += [field for field in EXPECTED_BREADTH if field in all_fields]
  fields += [field for field in PYDAMAGE if field in all_fields]
  fields = ["project"] + fields
  with a.output.open("w",newline="") as h:
   w=csv.DictWriter(h,fieldnames=fields,delimiter="\t",extrasaction="ignore"); w.writeheader(); w.writerows(rows)
 elif a.mode=="consensus":
  out=[]
  for i,(sp,cp) in enumerate(zip(a.stats,a.consensus)):
   if a.status and a.status[i].exists():
    import json
    if json.loads(a.status[i].read_text()).get("state") != "success": continue
   with sp.open() as h: row=next(csv.DictReader(h,delimiter="\t"))
   try: keep=float(row.get(a.column,"nan"))>a.threshold
   except ValueError: keep=False
   if keep and cp.exists():
    for rec in SeqIO.parse(cp,"fasta"):
     # Preserve Panmap's original sample-consensus FASTA header, matching
     # all_consensus.fna.
     out.append(rec)
  with a.output.open("w") as h: SeqIO.write(out,h,"fasta")
 else:
  seen=set(); out=[]
  for path in a.inputs:
   for rec in SeqIO.parse(path,"fasta"):
    key=(rec.id,str(rec.seq))
    if key not in seen: seen.add(key); out.append(rec)
  with a.output.open("w") as h: SeqIO.write(out,h,"fasta")
if __name__=="__main__": main()
