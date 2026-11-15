#!/usr/bin/env python3
"""
Distancia SNP para VCF final de Clair3, usando exactamente el mismo shared.bed
(callable compartido - máscaras) que la rama BCFtools.

No impone el filtro AF de BCFtools: Clair3 es un caller distinto y se respeta
su genotipo haploide/PASS. Sólo se cuentan SNP bialélicos PASS con genotipo ALT.
"""
import argparse, csv
import pysam

p = argparse.ArgumentParser()
p.add_argument("sample_a")
p.add_argument("vcf_a")
p.add_argument("sample_b")
p.add_argument("vcf_b")
p.add_argument("shared_bed")
p.add_argument("reference")
p.add_argument("output")
p.add_argument("--details", required=True)
a = p.parse_args()

def bed_intervals(path):
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                c,s,e = line.split()[:3]
                yield c,int(s),int(e)

def called_snps(vcf_path, chrom, start, end):
    d = {}
    with pysam.VariantFile(vcf_path) as v:
        for r in v.fetch(chrom,start,end):
            if len(r.ref) != 1 or not r.alts or len(r.alts) != 1 or len(r.alts[0]) != 1:
                continue
            if list(r.filter.keys()) not in ([], ["PASS"]):
                continue
            sm = next(iter(r.samples.values()))
            gt = sm.get("GT")
            if not gt or gt[0] is None or gt[0] == 0:
                continue
            d[r.pos-1] = r.alts[gt[0]-1].upper()
    return d

ref = pysam.FastaFile(a.reference)
n_bp=n_snp=0
details=[]
for chrom,start,end in bed_intervals(a.shared_bed):
    n_bp += end-start
    va=called_snps(a.vcf_a,chrom,start,end)
    vb=called_snps(a.vcf_b,chrom,start,end)
    seq=ref.fetch(chrom,start,end).upper()
    for off,rb in enumerate(seq):
        pos=start+off
        aa=va.get(pos,rb); bb=vb.get(pos,rb)
        if aa != bb:
            n_snp += 1
            details.append({
                "chrom":chrom,"pos":pos+1,"ref":rb,
                "allele_a":aa,"allele_b":bb,
                "caller":"Clair3"
            })

rate = (n_snp/n_bp*1e6) if n_bp else 0.0
with open(a.output,"w",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["sample_a","sample_b","callable_shared_bp","snp_distance","snp_per_mbp","caller"])
    w.writerow([a.sample_a,a.sample_b,n_bp,n_snp,f"{rate:.3f}","Clair3"])
with open(a.details,"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["chrom","pos","ref","allele_a","allele_b","caller"],delimiter="\t")
    w.writeheader(); w.writerows(details)
