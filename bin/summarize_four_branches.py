#!/usr/bin/env python3
import argparse,csv
p=argparse.ArgumentParser()
p.add_argument("--sample-a",required=True);p.add_argument("--sample-b",required=True)
p.add_argument("--species",required=True);p.add_argument("--reference",required=True)
p.add_argument("--bcf-distance",required=True);p.add_argument("--bcf-methyl",required=True)
p.add_argument("--clair-distance");p.add_argument("--clair-methyl")
p.add_argument("--out",required=True)
a=p.parse_args()
def last(path):
    if not path:return None
    try:
        r=list(csv.DictReader(open(path),delimiter="\t"))
        return r[-1] if r else None
    except FileNotFoundError:return None
b=last(a.bcf_distance); bm=last(a.bcf_methyl); c=last(a.clair_distance); cm=last(a.clair_methyl)
rows=[]
if b:
    rows.append(("BCFtools","NO",b.get("snp_distance",""),b.get("callable_shared_bp",""),"observed FASTQ caller output"))
if bm:
    rows.append(("BCFtools","HYPOTHETICAL_MOTIF",bm.get("snp_after_hypothetical_methylation",""),b.get("callable_shared_bp","") if b else "","motif-sensitivity; not observed methylation"))
if c:
    rows.append(("Clair3","NO",c.get("snp_distance",""),c.get("callable_shared_bp",""),"Clair3 haploid_precise"))
if cm:
    rows.append(("Clair3","HYPOTHETICAL_MOTIF",cm.get("snp_after_hypothetical_methylation",""),c.get("callable_shared_bp","") if c else "","motif-sensitivity; not observed methylation"))
with open(a.out,"w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["sample_a","sample_b","species","reference","caller","methylation_assumption","snp_distance","callable_shared_bp","interpretation"])
    for caller,meth,snp,bp,note in rows:
        w.writerow([a.sample_a,a.sample_b,a.species,a.reference,caller,meth,snp,bp,note])
