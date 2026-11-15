#!/usr/bin/env python3
"""Optional methylation gate. Never infers methylation from FASTQ. Summarizes BAM MM/ML availability; POD5/FAST5 requires an external caller configured by the user."""
import argparse,os,csv,subprocess
p=argparse.ArgumentParser(); p.add_argument('--sample',required=True); p.add_argument('--bam'); p.add_argument('--signal-dir'); p.add_argument('--out',required=True); a=p.parse_args()
status='not_available'; evidence='none'; detail='FASTQ-only: methylation not demonstrated'
if a.bam and os.path.exists(a.bam):
 try:
  s=subprocess.run(['samtools','view',a.bam],capture_output=True,text=True,check=True).stdout[:2000000]
  if '\tMM:Z:' in s and '\tML:B:' in s: status='available'; evidence='BAM_MM_ML'; detail='modified-base tags detected'
 except Exception: pass
if status=='not_available' and a.signal_dir and os.path.isdir(a.signal_dir): status='signal_present_caller_required'; evidence='POD5_FAST5'; detail='raw signal detected; configure validated modified-base caller before interpretation'
with open(a.out,'w',newline='') as f:
 w=csv.DictWriter(f,['sample','status','evidence','detail'],delimiter='\t'); w.writeheader(); w.writerow({'sample':a.sample,'status':status,'evidence':evidence,'detail':detail})
