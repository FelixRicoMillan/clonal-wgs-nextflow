#!/usr/bin/env python3
"""
ANEXO (fuera del pipeline): ¿las diferencias que deja la regla C entre aislados son
errores que el método ya comete dentro de UNA sola muestra?

Las pruebas de mitades (prueba_mitades.py) producen listas de posiciones donde el método
da falsos SNP (anexos/salida_mitades*/falsos_C_rep*.tsv). Este script:

  1. calcula, para cada pareja de aislados del estudio, las diferencias con la regla C
     (las mismas de distancias_comparadas.py: máscaras, AF >= min-af, DP >= min-dp,
     sitios ambiguos ignorados);
  2. marca cada diferencia como «coincide» si su posición (y su alelo) aparece en alguna
     lista de falsos SNP, y como «sin explicar» si no;
  3. estima cuántas coincidencias cabría esperar por puro azar.

Uso (desde la carpeta del proyecto):
  python3 anexos/diferencias_vs_falsos.py --ref-dir RUTA/core_snp/ref_GCF_000008865.2 \\
      --falsos "anexos/salida_mitades*/falsos_C_rep*.tsv" --out anexos/diferencias_vs_falsos

Lectura: una COINCIDENCIA es informativa (esa diferencia es un error ya visto en una sola
muestra). Que NO coincida no demuestra que sea real: la lista sale de pocas pruebas y no es
exhaustiva. No modifica nada del estudio: solo escribe en --out.
"""
import argparse
import glob
import itertools
import os
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _cand in (HERE, HERE.parent / "bin"):
    if (_cand / "distancias_comparadas.py").is_file():
        sys.path.insert(0, str(_cand))
        break
try:
    import distancias_comparadas as dc
except ImportError:
    sys.exit("ERROR: no encuentro distancias_comparadas.py (debe estar junto a este script o en ../bin)")


def read_falsos(pattern):
    """{(chrom, pos1): [(alt, origen), ...]} a partir de los falsos_C_rep*.tsv."""
    out = defaultdict(list)
    files = sorted(glob.glob(pattern))
    for f in files:
        origen = Path(f).parent.name
        with open(f) as fh:
            next(fh, None)
            for ln in fh:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 4 and p[1].isdigit():
                    out[(p[0], int(p[1]))].append((p[3], origen))
    return out, files


def c_differences(ref_dir, sa, sb, masks, a):
    """Diferencias de la regla C entre dos aislados: {(chrom,pos0): (quién, alt, af)}."""
    cal = {s: dc.read_bed(f"{ref_dir}/{s}/{s}.callable.bed") for s in (sa, sb)}
    shared = dc.subtract(dc.intersect(cal[sa], cal[sb]), masks)
    idx = dc.index(shared)
    ca, ra = dc.read_calls(f"{ref_dir}/{sa}/{sa}.vcf.gz", idx, a.min_dp, a.min_af)
    cb, rb = dc.read_calls(f"{ref_dir}/{sb}/{sb}.vcf.gz", idx, a.min_dp, a.min_af)
    diffs = dc.differences(ca, cb)
    ria, rib = dc.rej_index(ra), dc.rej_index(rb)
    keep = {}
    for key, (who, alt) in diffs.items():
        if who == "AMBAS":
            keep[key] = ("AMBAS", f"{ca[key][1]}/{cb[key][1]}", min(ca[key][3], cb[key][3]))
        elif not dc.weak_evidence([rib if who == "A" else ria], key, alt, a.ambiguous_min_af):
            keep[key] = (who, alt, (ca if who == "A" else cb)[key][3])
    return keep, dc.bp(shared), len(diffs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--falsos", default="anexos/salida_mitades*/falsos_C_rep*.tsv")
    ap.add_argument("--out", default="anexos/diferencias_vs_falsos")
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--ventana", type=int, default=0,
                    help="pb de tolerancia en la posición (0 = posición y alelo exactos; >0 = solo posición)")
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-af", type=float, default=0.80)
    ap.add_argument("--ambiguous-min-af", type=float, default=0.30)
    a = ap.parse_args()

    d = a.ref_dir.rstrip("/")
    samples = a.samples or sorted(s for s in os.listdir(d)
                                  if os.path.isfile(f"{d}/{s}/{s}.vcf.gz") and os.path.isfile(f"{d}/{s}/{s}.callable.bed"))
    if len(samples) < 2:
        sys.exit("ERROR: menos de 2 muestras con VCF y callable.bed")
    falsos, files = read_falsos(a.falsos)
    if not falsos:
        sys.exit(f"ERROR: no hay posiciones falsas en {a.falsos} (¿se ha ejecutado prueba_mitades.py?)")
    print(f"Posiciones falsas únicas: {len(falsos)} (de {len(files)} ficheros: "
          f"{', '.join(sorted({Path(f).parent.name for f in files}))})")
    masks = dc.union(*[dc.read_bed(dc.find_one(f"{d}/*.{n}_mask.bed"))
                       for n in ("homopolymer", "repeat", "prophage", "methylation_motif")])

    def match(chrom, pos1, alt):
        hits = []
        for off in range(-a.ventana, a.ventana + 1):
            for falt, origen in falsos.get((chrom, pos1 + off), []):
                if a.ventana > 0 or falt in alt.split("/"):
                    hits.append((pos1 + off, falt, origen))
        return hits

    Path(a.out).mkdir(parents=True, exist_ok=True)
    rows, resumen = [], []
    for sa, sb in itertools.combinations(samples, 2):
        keep, cbp, nB = c_differences(d, sa, sb, masks, a)
        n_match = 0
        for (chrom, p0), (who, alt, af) in sorted(keep.items()):
            hits = match(chrom, p0 + 1, alt)
            n_match += bool(hits)
            muestra = sa if who == "A" else sb if who == "B" else "ambas"
            rows.append([f"{sa}_vs_{sb}", chrom, p0 + 1, alt, muestra, round(af, 3), "coincide" if hits else "sin explicar",
                         ";".join(sorted({h[2] for h in hits}))])
        n = len(keep)
        azar = n * len(falsos) * (2 * a.ventana + 1) / cbp if cbp else 0
        resumen.append((f"{sa} vs {sb}", nB, n, n_match, n - n_match, azar))

    with open(Path(a.out) / "diferencias_C.tsv", "w") as fh:
        fh.write("pareja\tcromosoma\tposicion\talt\tmuestra_con_alt\taf\testado\tpruebas_donde_aparece\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    w = max(len(r[0]) for r in resumen)
    print(f"\n{'pareja':{w}}  {'B':>4} {'C':>4} {'coinciden':>10} {'sin explicar':>13} {'coinc. esperadas por azar':>27}")
    for nom, nB, n, m, s, az in resumen:
        print(f"{nom:{w}}  {nB:>4} {n:>4} {m:>10} {s:>13} {az:>27.4f}")
    tot_n = sum(r[2] for r in resumen)
    tot_m = sum(r[3] for r in resumen)
    print(f"\nTotal: {tot_m} de {tot_n} diferencias C coinciden con una posición falsa conocida.")
    print(f"Detalle por diferencia: {Path(a.out) / 'diferencias_C.tsv'}")


if __name__ == "__main__":
    main()
