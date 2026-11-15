#!/usr/bin/env python3
"""Compare SNP detail tables; report coordinates shared or unique per caller."""
import argparse
import csv
from pathlib import Path


def keys(path):
    with open(path, encoding='utf-8', newline='') as fh:
        rows = csv.DictReader(fh, delimiter='\t')
        columns = rows.fieldnames or []
        chrom = next((c for c in columns if c.lower() in ('chrom', 'chromosome', 'contig', 'chr', '#chrom', 'reference')), None)
        pos = next((c for c in columns if c.lower() in ('pos', 'position', 'site', 'coordinate', 'ref_pos')), None)
        if not chrom or not pos:
            raise ValueError(f'Columnas de posición no reconocidas en {path}: {columns}')
        return {(r[chrom], r[pos]) for r in rows if r.get(chrom) and r.get(pos)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('bcftools_details', type=Path)
    p.add_argument('gatk_details', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    b, g = keys(a.bcftools_details), keys(a.gatk_details)
    with a.output.open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['bcftools_sites', 'gatk_sites', 'shared_sites', 'bcftools_only', 'gatk_only', 'jaccard'])
        writer.writerow([len(b), len(g), len(b & g), len(b - g), len(g - b),
                         f'{len(b & g) / len(b | g):.6f}' if b | g else 'NA'])


if __name__ == '__main__':
    main()
