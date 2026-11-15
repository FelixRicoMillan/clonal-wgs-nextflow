#!/usr/bin/env python3
import sys
fa,n,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]; chrom=None; seq=[]
def emit(c,s,o):
 if c is None:return
 s=''.join(s).upper(); i=0
 while i<len(s):
  j=i+1
  while j<len(s) and s[j]==s[i]: j+=1
  if j-i>=n: o.write(f'{c}\t{i}\t{j}\n')
  i=j
with open(out,'w') as o, open(fa) as f:
 for l in f:
  if l.startswith('>'): emit(chrom,seq,o); chrom=l[1:].split()[0]; seq=[]
  else: seq.append(l.strip())
 emit(chrom,seq,o)
