#!/usr/bin/env python3
"""Auditable pairwise SNP distance from two haploid VCFs on the SAME reference.

Counts only high-confidence single-nucleotide substitutions inside the shared
callable BED. Indels/MNPs are not SNPs. A missing VCF record inside callable
space is interpreted as the reference allele. Variant records failing FILTER,
DP or AF criteria are not counted as variants and are listed in the
<output>.rejected.tsv audit file, but at those positions the sample is treated
like reference (it has no accepted call). A site where one sample has an
accepted variant and the other only a rejected record (e.g. LOW_AF) therefore
counts as a difference. distancias_comparadas.py (distance C) reports a variant
that ignores such sites.

Usage:
  compute_snp_distance.py A A.vcf.gz B B.vcf.gz shared.bed reference.fa out.tsv \
      [--min-dp 10] [--min-af 0.80] [--details out.details.tsv]
"""
from __future__ import annotations
import argparse, bisect, gzip, os, sys
from collections import defaultdict


def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_bed(path):
    by = defaultdict(list); total = 0
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"): continue
            c,s,e = ln.split()[:3]; s=int(s); e=int(e)
            if e <= s: continue
            by[c].append((s,e)); total += e-s
    # merge defensively
    merged={}; total2=0
    for c, arr in by.items():
        arr.sort(); out=[]
        for s,e in arr:
            if out and s <= out[-1][1]: out[-1]=(out[-1][0], max(out[-1][1],e))
            else: out.append((s,e))
        merged[c]=out; total2 += sum(e-s for s,e in out)
    return merged,total2


def in_bed(bed, chrom, pos0):
    arr=bed.get(chrom)
    if not arr: return False
    starts=[x[0] for x in arr]
    i=bisect.bisect_right(starts,pos0)-1
    return i>=0 and arr[i][0] <= pos0 < arr[i][1]


def parse_sample(fmt, sample):
    keys=fmt.split(":"); vals=sample.split(":")
    d=dict(zip(keys,vals))
    gt=d.get("GT",".").replace("|","/").split("/")[0]
    try: gt_i=int(gt)
    except Exception: gt_i=None
    try: dp=int(d.get("DP","."))
    except Exception: dp=None
    ad=[]
    try: ad=[int(x) for x in d.get("AD","").split(",") if x not in ("", ".")]
    except Exception: ad=[]
    return gt_i,dp,ad


def read_calls(path, bed, min_dp, min_af):
    calls={}; rejected=[]
    with opn(path) as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f=ln.rstrip("\n").split("\t")
            if len(f)<10: continue
            chrom,pos,_,ref,alt,qual,flt,info,fmt,sample=f[:10]
            pos0=int(pos)-1
            if not in_bed(bed,chrom,pos0): continue
            alts=alt.split(",") if alt not in (".","") else []
            gt,dp,ad=parse_sample(fmt,sample)
            if gt in (None,0):
                continue
            reason=None; allele=None; af=None
            if flt not in ("PASS","."): reason="FILTER"
            elif gt > len(alts): reason="BAD_GT"
            else:
                allele=alts[gt-1]
                if len(ref)!=1 or len(allele)!=1 or ref not in "ACGTNacgtn" or allele not in "ACGTNacgtn": reason="NON_SNP"
                elif dp is None or dp < min_dp: reason="LOW_DP"
                else:
                    alt_depth=ad[gt] if len(ad)>gt else None
                    if alt_depth is None: reason="NO_AD"
                    else:
                        af=alt_depth/dp if dp else 0.0
                        if af < min_af: reason="LOW_AF"
            rec=(ref.upper(), allele.upper() if allele else None, dp, af, reason)
            if reason: rejected.append((chrom,int(pos),*rec))
            else: calls[(chrom,pos0)]=rec
    return calls,rejected


def main():
    p=argparse.ArgumentParser()
    p.add_argument("sample_a"); p.add_argument("vcf_a"); p.add_argument("sample_b"); p.add_argument("vcf_b")
    p.add_argument("shared_bed"); p.add_argument("reference_fasta"); p.add_argument("output_tsv")
    p.add_argument("--min-dp",type=int,default=10); p.add_argument("--min-af",type=float,default=0.80)
    p.add_argument("--details",default=None)
    a=p.parse_args()
    bed,shared_bp=load_bed(a.shared_bed)
    ca,ra=read_calls(a.vcf_a,bed,a.min_dp,a.min_af); cb,rb=read_calls(a.vcf_b,bed,a.min_dp,a.min_af)
    diffs=[]
    for key in sorted(set(ca)|set(cb)):
        chrom,pos0=key
        rec=ca.get(key) or cb.get(key); ref=rec[0]
        aa=ca[key][1] if key in ca else ref; ab=cb[key][1] if key in cb else ref
        if aa != ab:
            diffs.append((chrom,pos0+1,ref,aa,ab,
                          ca.get(key,(None,None,None,None,None))[2],ca.get(key,(None,None,None,None,None))[3],
                          cb.get(key,(None,None,None,None,None))[2],cb.get(key,(None,None,None,None,None))[3]))
    details=a.details or os.path.splitext(a.output_tsv)[0]+".details.tsv"
    with open(details,"w") as out:
        out.write("chrom\tpos\tref\tallele_a\tallele_b\tdp_a\taf_a\tdp_b\taf_b\n")
        for r in diffs: out.write("\t".join("NA" if x is None else (f"{x:.4f}" if isinstance(x,float) else str(x)) for x in r)+"\n")
    with open(a.output_tsv,"w") as out:
        out.write("sample_a\tsample_b\tcallable_shared_bp\tsnp_distance\tsnp_per_mbp\tmin_dp\tmin_af\tdetails_file\trejected_a\trejected_b\n")
        rate=(len(diffs)*1e6/shared_bp) if shared_bp else 0
        out.write(f"{a.sample_a}\t{a.sample_b}\t{shared_bp}\t{len(diffs)}\t{rate:.3f}\t{a.min_dp}\t{a.min_af:.3f}\t{details}\t{len(ra)}\t{len(rb)}\n")
    rejpath=os.path.splitext(a.output_tsv)[0]+".rejected.tsv"
    with open(rejpath,"w") as out:
        out.write("sample\tchrom\tpos\tref\talt\tdp\taf\treason\n")
        for sid,rows in ((a.sample_a,ra),(a.sample_b,rb)):
            for r in rows: out.write(sid+"\t"+"\t".join("NA" if x is None else str(x) for x in r)+"\n")

if __name__=="__main__": main()
