#!/usr/bin/env python3
"""
BED con los sitios de motivos de metilación de la especie en la referencia.

Uso: make_methylation_motif_mask.py REFERENCIA.fasta "Escherichia coli" SALIDA.bed

- Solo se enmascaran los motivos marcados como methylation_related en bin/species/
  (Escherichia coli: Dam GATC y Dcm CC[AT]GG). Klebsiella y S. aureus: BED vacío.
- Se buscan ambas hebras y se fusionan los intervalos solapados.
- NO demuestra metilación: con FASTQ sin señal cruda es una máscara conservadora
  para evitar los falsos SNP de ONT en motivos Dcm descritos por Greig et al.
  (GigaScience 2019; Microb Genom 2021).
"""
import re
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from species.registry import get_species_config

COMP = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def methylation_patterns(species):
    try:
        cfg = get_species_config(species)
    except ValueError as exc:
        print(f"AVISO: {exc}. Se genera una máscara vacía.", file=sys.stderr)
        return []
    motifs = cfg.get("ont_artifacts", {}).get("motifs", [])
    return [(m["name"], m["pattern"]) for m in motifs if m.get("methylation_related")]


def find_intervals(seq, pattern):
    """Intervalos [ini, fin) 0-based del patrón en ambas hebras (con solapes)."""
    n = len(seq)
    out = []
    rx = re.compile(r"(?=(" + pattern + r"))", re.I)
    for m in rx.finditer(seq):
        out.append((m.start(), m.start() + len(m.group(1))))
    rc = seq.translate(COMP)[::-1]
    for m in rx.finditer(rc):
        s, e = m.start(), m.start() + len(m.group(1))
        out.append((n - e, n - s))
    return out


def merge(intervals):
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    ref_path, species, out_path = sys.argv[1:]
    patterns = methylation_patterns(species)
    seqs = read_fasta(ref_path)
    total_len = sum(len(s) for s in seqs.values())
    masked = 0
    with open(out_path, "w") as out:
        for chrom, seq in seqs.items():
            intervals = []
            for _name, pat in patterns:
                intervals.extend(find_intervals(seq, pat))
            for s, e in merge(intervals):
                out.write(f"{chrom}\t{s}\t{e}\n")
                masked += e - s
    names = ",".join(n for n, _ in patterns) or "ninguno"
    pct = 100.0 * masked / total_len if total_len else 0.0
    print(f"Máscara de metilación [{species}] motivos={names}: {masked} bp "
          f"({pct:.2f} % de {total_len} bp)", file=sys.stderr)


if __name__ == "__main__":
    main()
