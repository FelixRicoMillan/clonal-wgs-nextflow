#!/usr/bin/env python3
import argparse,csv,collections
p=argparse.ArgumentParser(description='Agrega QC de referencias a nivel de grupo'); p.add_argument('metrics_tsv'); p.add_argument('output_tsv'); a=p.parse_args()
g=collections.defaultdict(list)
with open(a.metrics_tsv) as f:
 for r in csv.DictReader(f,delimiter='\t'):
  try:
   r['mapped_fraction']=float(r['mapped_reads'])/max(1,float(r['total_reads'])); r['callable_bp']=int(float(r['callable_bp'])); r['mean_depth']=float(r['mean_depth']); g[r['reference']].append(r)
  except (KeyError,ValueError) as e: print(f'WARNING: fila QC omitida: {e}',file=__import__('sys').stderr)
fields=['reference','n_samples','min_mapped_fraction','mean_mapped_fraction','min_callable_bp','mean_callable_bp','min_mean_depth','mean_depth']
with open(a.output_tsv,'w',newline='') as f:
 w=csv.DictWriter(f,fields,delimiter='\t'); w.writeheader()
 for ref,rs in sorted(g.items()):
  mf=[x['mapped_fraction'] for x in rs]; cb=[x['callable_bp'] for x in rs]; dp=[x['mean_depth'] for x in rs]
  w.writerow({'reference':ref,'n_samples':len(rs),'min_mapped_fraction':f'{min(mf):.6f}','mean_mapped_fraction':f'{sum(mf)/len(mf):.6f}','min_callable_bp':min(cb),'mean_callable_bp':f'{sum(cb)/len(cb):.1f}','min_mean_depth':f'{min(dp):.3f}','mean_depth':f'{sum(dp)/len(dp):.3f}'})
