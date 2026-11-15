#!/usr/bin/env python3
import argparse,csv,gzip,statistics,os
p=argparse.ArgumentParser(description='QC resumido de FASTQ ONT'); p.add_argument('fastq'); p.add_argument('output_tsv'); a=p.parse_args()
op=gzip.open if a.fastq.endswith('.gz') else open
lens=[]; qsum=0; qn=0; n=0; bases=0
with op(a.fastq,'rt',errors='replace') as f:
    while True:
        h=f.readline()
        if not h: break
        seq=f.readline().strip(); f.readline(); qual=f.readline().strip()
        if not qual: break
        L=len(seq); n+=1; bases+=L; lens.append(L)
        if qual: qsum+=sum(map(ord,qual))-33*len(qual); qn+=len(qual)
ls=sorted(lens,reverse=True); half=bases/2; cum=0; n50=0
for L in ls:
    cum+=L
    if cum>=half: n50=L; break
row={'sample':os.path.basename(a.fastq).split('.')[0],'reads':n,'bases':bases,'mean_length':round(bases/n,2) if n else 0,'median_length':statistics.median(lens) if lens else 0,'n50':n50,'mean_q':round(qsum/qn,2) if qn else 0}
with open(a.output_tsv,'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=row.keys(),delimiter='\t'); w.writeheader(); w.writerow(row)
