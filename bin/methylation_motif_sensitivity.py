#!/usr/bin/env python3
"""
Análisis HIPOTÉTICO de sensibilidad a metilación desde FASTQ.

No demuestra metilación. Para Escherichia coli, en modo auto, considera los
motivos canónicos Dam (GATC) y Dcm (CCWGG) como "supuestamente metilados" y
recalcula la distancia excluyendo SNP que solapan esos motivos.

Para otras especies NO se transfieren silenciosamente motivos de E. coli.
Se pueden proporcionar motivos regex explícitos con --motif.
"""
import argparse,csv,re
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("details_tsv")
p.add_argument("reference_fasta")
p.add_argument("output_tsv")
p.add_argument("--species",default="")
p.add_argument("--caller",default="")
p.add_argument("--motif",action="append",default=[])
a=p.parse_args()

def fasta(path):
    d={}; n=None; s=[]
    for line in open(path):
        if line.startswith(">"):
            if n: d[n]="".join(s).upper()
            n=line[1:].split()[0]; s=[]
        else: s.append(line.strip())
    if n: d[n]="".join(s).upper()
    return d

motifs=list(a.motif)
source="USER"
if not motifs:
    sp=a.species.lower()
    if "escherichia coli" in sp or sp.strip() in ("e. coli","escherichia"):
        motifs=[r"GATC",r"CC[AT]GG"]
        source="AUTO_ECOLI_DAM_DCM"
    else:
        source="NO_SPECIES_SPECIFIC_MOTIFS"

ref=fasta(a.reference_fasta)
rows=list(csv.DictReader(open(a.details_tsv),delimiter="\t"))
kept=[]; removed=[]
for x in rows:
    chrom=x.get("chrom",""); pos=int(x.get("pos","0"))-1
    seq=ref.get(chrom,"")
    hit=[]
    if seq and motifs:
        # Buscar motivos que puedan solapar la posición SNP.
        lo=max(0,pos-8); hi=min(len(seq),pos+9)
        window=seq[lo:hi]
        for pat in motifs:
            for m in re.finditer(pat,window,re.I):
                s=lo+m.start(); e=lo+m.end()
                if s <= pos < e:
                    hit.append(pat); break
    y=dict(x); y["hypothetical_methylation_motif"]=";".join(hit) if hit else ""
    (removed if hit else kept).append(y)

with open(a.output_tsv,"w",newline="") as f:
    fields=["caller","species","assumption","motif_source","motifs",
            "snp_original","snp_removed_motif","snp_after_hypothetical_methylation"]
    w=csv.DictWriter(f,fieldnames=fields,delimiter="\t"); w.writeheader()
    w.writerow({
        "caller":a.caller,
        "species":a.species,
        "assumption":"FASTQ_NO_PROOF; motif sites treated as methylated for sensitivity only",
        "motif_source":source,
        "motifs":";".join(motifs) if motifs else "NONE",
        "snp_original":len(rows),
        "snp_removed_motif":len(removed),
        "snp_after_hypothetical_methylation":len(kept),
    })

detail_out=str(Path(a.output_tsv).with_suffix(""))+".details.tsv"
fields=list(rows[0].keys())+["hypothetical_methylation_motif"] if rows else [
    "chrom","pos","hypothetical_methylation_motif"
]
with open(detail_out,"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(kept)
