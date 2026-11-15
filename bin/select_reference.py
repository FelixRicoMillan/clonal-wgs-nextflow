#!/usr/bin/env python3
"""Rank references for a clonality group. Conservative ranking prioritizes the worst-covered isolate: min mapped fraction, min callable bp, then mean metrics/depth."""
import argparse,csv,sys
p=argparse.ArgumentParser(); p.add_argument('group_metrics_tsv'); p.add_argument('output_tsv'); a=p.parse_args(); rows=[]
with open(a.group_metrics_tsv) as f:
 for ln,r in enumerate(csv.DictReader(f,delimiter='\t'),2):
  try:
   for k in ['min_mapped_fraction','mean_mapped_fraction','mean_callable_bp','min_mean_depth','mean_depth']: r[k]=float(r[k])
   r['min_callable_bp']=int(float(r['min_callable_bp'])); r['n_samples']=int(r['n_samples']); rows.append(r)
  except (KeyError,ValueError) as e: print(f'WARNING línea {ln}: {e}',file=sys.stderr)
if not rows: raise SystemExit('ERROR: no hay referencias evaluables')
rows.sort(key=lambda r:(r['min_mapped_fraction'],r['min_callable_bp'],r['mean_mapped_fraction'],r['mean_callable_bp'],r['min_mean_depth'],r['mean_depth']),reverse=True)
fields=['rank','reference','n_samples','min_mapped_fraction','mean_mapped_fraction','min_callable_bp','mean_callable_bp','min_mean_depth','mean_depth']
with open(a.output_tsv,'w',newline='') as f:
 w=csv.DictWriter(f,fields,delimiter='\t'); w.writeheader()
 for i,r in enumerate(rows,1): w.writerow({'rank':i,**{k:r[k] for k in fields if k!='rank'}})
