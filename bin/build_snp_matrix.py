#!/usr/bin/env python3
"""Build a symmetric SNP-distance matrix from the selected-reference pairwise table."""
import argparse,csv
p=argparse.ArgumentParser(); p.add_argument('pairwise_tsv'); p.add_argument('matrix_tsv'); a=p.parse_args(); pairs=[]; ids=set()
with open(a.pairwise_tsv) as f:
    for r in csv.DictReader(f,delimiter='\t'):
        A=r.get('sample_a',''); B=r.get('sample_b',''); v=r.get('snp_distance','')
        if not A or not B or v in ('','NA'): continue
        ids|={A,B}; pairs.append((A,B,v))
ids=sorted(ids)
if len(ids) < 2:
    raise SystemExit('Matriz SNP omitida: no hay al menos una comparación válida entre 2 muestras')
d={(a,b):v for a,b,v in pairs}; d.update({(b,a):v for a,b,v in pairs})
with open(a.matrix_tsv,'w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['sample']+ids)
    for a0 in ids: w.writerow([a0]+[0 if a0==b else d.get((a0,b),'NA') for b in ids])
