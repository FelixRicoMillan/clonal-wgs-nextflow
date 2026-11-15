#!/usr/bin/env python3
"""Build a Neighbor-Joining tree from a complete SNP distance matrix.
Exits cleanly when fewer than two samples or incomplete distances are present.
"""
import argparse, csv, math
p=argparse.ArgumentParser(); p.add_argument('matrix_tsv'); p.add_argument('newick'); a=p.parse_args()
try:
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    from Bio import Phylo
except ImportError:
    raise SystemExit('Biopython no disponible: matriz SNP creada; árbol omitido')
with open(a.matrix_tsv, newline='') as f:
    rows=list(csv.reader(f, delimiter='\t'))
if not rows or len(rows[0]) < 3 or len(rows) < 3:
    raise SystemExit('Árbol omitido: se necesitan al menos 2 muestras con una distancia SNP válida')
names=rows[0][1:]
if len(names) < 2 or len(rows[1:]) != len(names):
    raise SystemExit('Árbol omitido: matriz SNP vacía o incompleta')
vals=[]
for i,r in enumerate(rows[1:]):
    if len(r) < len(names)+1:
        raise SystemExit('Árbol omitido: matriz SNP incompleta')
    lower=[]
    for x in r[1:i+2]:
        if x in ('', 'NA', 'NaN', 'nan'):
            raise SystemExit('Árbol omitido: faltan distancias SNP entre alguna pareja')
        try: lower.append(float(x))
        except ValueError: raise SystemExit(f'Árbol omitido: distancia no numérica: {x!r}')
    vals.append(lower)
dm=DistanceMatrix(names, vals)
tree=DistanceTreeConstructor().nj(dm)
Phylo.write(tree, a.newick, 'newick')
