#!/usr/bin/env python3
"""
Tabla comparada de distancias SNP a partir de los resultados de la fase 2.

No remapea nada: lee los VCF, las regiones callable y las máscaras que ya están en
la carpeta de la referencia (outputs/phase2/core_snp/ref_<ACC>/) y calcula, por pareja,
cuatro distancias que hasta ahora el informe no mostraba a la vez:

  A  cruda            sin máscara de motivos de metilación (sí repeticiones, profagos, homopolímeros)
  B  con máscara      además excluye los sitios GATC / CC[AT]GG de la especie (= informe con parche)
  C  sin ambiguos     B, ignorando posiciones donde la otra muestra lleva la MISMA variante
                      por debajo del umbral de AF (no se cuentan como referencia, se ignoran)
  D  consenso         C exigiendo que BCFtools y GATK coincidan

Uso:
  python3 distancias_comparadas.py RUTA/ref_GCF_000008865.2 [--ambiguous-min-af 0.30] [--out tabla.tsv]

Las máscaras de motivos NO demuestran metilación: excluyen todos los sitios con el motivo,
estén metilados o no (suposición conservadora sin señal cruda FAST5/POD5).
"""
import argparse
import bisect
import glob
import gzip
import itertools
import os
import sys
from collections import defaultdict


# ----------------------------------------------------------------- BED
def read_bed(path):
    by = defaultdict(list)
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            c, s, e = ln.split()[:3]
            s, e = int(s), int(e)
            if e > s:
                by[c].append((s, e))
    return {c: merge(v) for c, v in by.items()}


def merge(arr):
    out = []
    for s, e in sorted(arr):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def union(*beds):
    by = defaultdict(list)
    for b in beds:
        for c, v in b.items():
            by[c].extend(v)
    return {c: merge(v) for c, v in by.items()}


def intersect(a, b):
    out = {}
    for c in a:
        if c not in b:
            continue
        res, i, j = [], 0, 0
        x, y = a[c], b[c]
        while i < len(x) and j < len(y):
            s, e = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            if s < e:
                res.append((s, e))
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        if res:
            out[c] = res
    return out


def subtract(a, b):
    out = {}
    for c, x in a.items():
        y = b.get(c, [])
        res, j = [], 0
        for s, e in x:
            cur = s
            while j < len(y) and y[j][1] <= cur:
                j += 1
            k = j
            while k < len(y) and y[k][0] < e:
                if y[k][0] > cur:
                    res.append((cur, y[k][0]))
                cur = max(cur, y[k][1])
                k += 1
            if cur < e:
                res.append((cur, e))
        if res:
            out[c] = res
    return out


def bp(bed):
    return sum(e - s for v in bed.values() for s, e in v)


def index(bed):
    return {c: ([s for s, _ in v], [e for _, e in v]) for c, v in bed.items()}


def in_bed(idx, chrom, pos0):
    if chrom not in idx:
        return False
    starts, ends = idx[chrom]
    i = bisect.bisect_right(starts, pos0) - 1
    return i >= 0 and starts[i] <= pos0 < ends[i]


# -------------------------------------- VCF (misma lógica que compute_snp_distance.py)
def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_sample(fmt, sample):
    d = dict(zip(fmt.split(":"), sample.split(":")))
    gt = d.get("GT", ".").replace("|", "/").split("/")[0]
    try:
        gt_i = int(gt)
    except Exception:
        gt_i = None
    try:
        dp = int(d.get("DP", "."))
    except Exception:
        dp = None
    try:
        ad = [int(x) for x in d.get("AD", "").split(",") if x not in ("", ".")]
    except Exception:
        ad = []
    return gt_i, dp, ad


def read_calls(path, idx, min_dp, min_af):
    calls, rejected = {}, []
    with opn(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            chrom, pos, _, ref, alt, _q, flt, _info, fmt, sample = f[:10]
            pos0 = int(pos) - 1
            if not in_bed(idx, chrom, pos0):
                continue
            alts = alt.split(",") if alt not in (".", "") else []
            gt, dp, ad = parse_sample(fmt, sample)
            if gt in (None, 0):
                continue
            reason = allele = af = None
            if flt not in ("PASS", "."):
                reason = "FILTER"
            elif gt > len(alts):
                reason = "BAD_GT"
            else:
                allele = alts[gt - 1]
                if len(ref) != 1 or len(allele) != 1 or ref not in "ACGTNacgtn" or allele not in "ACGTNacgtn":
                    reason = "NON_SNP"
                elif dp is None or dp < min_dp:
                    reason = "LOW_DP"
                else:
                    alt_depth = ad[gt] if len(ad) > gt else None
                    if alt_depth is None:
                        reason = "NO_AD"
                    else:
                        af = alt_depth / dp if dp else 0.0
                        if af < min_af:
                            reason = "LOW_AF"
            rec = (ref.upper(), allele.upper() if allele else None, dp, af, reason)
            if reason:
                rejected.append((chrom, int(pos), *rec))
            else:
                calls[(chrom, pos0)] = rec
    return calls, rejected


def differences(ca, cb):
    """Posiciones con llamada distinta. Devuelve {key: (muestra_que_lleva_alt, alt)}."""
    out = {}
    for key in set(ca) | set(cb):
        ref = (ca.get(key) or cb.get(key))[0]
        aa = ca[key][1] if key in ca else ref
        ab = cb[key][1] if key in cb else ref
        if aa != ab:
            if key in ca and key in cb:
                out[key] = ("AMBAS", None)          # ambas con alt distinto: diferencia firme
            elif key in ca:
                out[key] = ("A", aa)
            else:
                out[key] = ("B", ab)
    return out


def rej_index(rejected):
    d = defaultdict(list)
    for chrom, pos1, _ref, allele, dp, af, reason in rejected:
        d[(chrom, pos1)].append((allele, af, reason))
    return d


def weak_evidence(rej_list, key, alt, floor):
    chrom, pos0 = key
    for rj in rej_list:
        for allele, af, reason in rj.get((chrom, pos0 + 1), []):
            if allele == alt and ((reason == "LOW_AF" and af is not None and af >= floor) or reason == "LOW_DP"):
                return True
    return False


# ----------------------------------------------------------------- programa
def find_one(pattern):
    hits = glob.glob(pattern)
    if len(hits) != 1:
        sys.exit(f"ERROR: se esperaba 1 fichero para {pattern!r} y hay {len(hits)}")
    return hits[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref_dir")
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-af", type=float, default=0.80)
    ap.add_argument("--ambiguous-min-af", type=float, default=0.30,
                    help="AF mínima de la otra muestra para considerar ambiguo un sitio (defecto 0.30)")
    ap.add_argument("--out", default="tabla_distancias_comparada.tsv")
    ap.add_argument("--check-against-pairs", action="store_true",
                    help="comparar B con pairs/*.snp_distance.tsv del pipeline")
    a = ap.parse_args()

    d = a.ref_dir.rstrip("/")
    samples = a.samples or sorted(
        s for s in os.listdir(d)
        if os.path.isfile(f"{d}/{s}/{s}.vcf.gz") and os.path.isfile(f"{d}/{s}/{s}.callable.bed"))
    if len(samples) < 2:
        sys.exit("ERROR: menos de 2 muestras con VCF y callable.bed")

    homo = read_bed(find_one(f"{d}/*.homopolymer_mask.bed"))
    rep = read_bed(find_one(f"{d}/*.repeat_mask.bed"))
    pro = read_bed(find_one(f"{d}/*.prophage_mask.bed"))
    mot = read_bed(find_one(f"{d}/*.methylation_motif_mask.bed"))
    mask_no_motif = union(homo, rep, pro)
    mask_motif = union(mask_no_motif, mot)
    print(f"Muestras: {', '.join(samples)}")
    print(f"Máscaras (bp): homopolímeros {bp(homo)} | repeticiones {bp(rep)} | profagos {bp(pro)} | "
          f"motivos {bp(mot)} | total sin motivos {bp(mask_no_motif)} | total con motivos {bp(mask_motif)}")

    callable_ = {s: read_bed(f"{d}/{s}/{s}.callable.bed") for s in samples}
    gatk_ok = all(os.path.isfile(f"{d}/{s}/gatk/{s}.gatk.vcf.gz") for s in samples)
    if not gatk_ok:
        print("AVISO: faltan VCF de GATK; se omiten las columnas de GATK y consenso")

    rows, sens = [], {}
    for sa, sb in itertools.combinations(samples, 2):
        inter = intersect(callable_[sa], callable_[sb])
        shared = {"A": subtract(inter, mask_no_motif), "B": subtract(inter, mask_motif)}
        res = {}
        for caller in (("bcf", "gatk") if gatk_ok else ("bcf",)):
            for lab in ("A", "B"):
                idx = index(shared[lab])
                path = (lambda s: f"{d}/{s}/{s}.vcf.gz") if caller == "bcf" else (lambda s: f"{d}/{s}/gatk/{s}.gatk.vcf.gz")
                ca, ra = read_calls(path(sa), idx, a.min_dp, a.min_af)
                cb, rb = read_calls(path(sb), idx, a.min_dp, a.min_af)
                res[(caller, lab)] = (differences(ca, cb), rej_index(ra), rej_index(rb))

        def cleaned(caller, floor, both_callers):
            diffs, ra, rb = res[(caller, "B")]
            keep = {}
            for key, (who, alt) in diffs.items():
                if who == "AMBAS":
                    keep[key] = (who, alt)
                    continue
                other = rb if who == "A" else ra
                sources = [other]
                if both_callers and gatk_ok:
                    o_caller = "gatk" if caller == "bcf" else "bcf"
                    _, oa, ob = res[(o_caller, "B")]
                    sources.append(ob if who == "A" else oa)
                if not weak_evidence(sources, key, alt, floor):
                    keep[key] = (who, alt)
            return keep

        A_b = len(res[("bcf", "A")][0])
        B_b = len(res[("bcf", "B")][0])
        C_b = len(cleaned("bcf", a.ambiguous_min_af, False))
        row = dict(par=f"{sa}_vs_{sb}", callable_sin_motivos=bp(shared["A"]), callable_con_motivos=bp(shared["B"]),
                   A_bcftools_cruda=A_b, B_bcftools_con_mascara=B_b, C_bcftools_sin_ambiguos=C_b)
        if gatk_ok:
            row["A_gatk_cruda"] = len(res[("gatk", "A")][0])
            row["B_gatk_con_mascara"] = len(res[("gatk", "B")][0])
            row["C_gatk_sin_ambiguos"] = len(cleaned("gatk", a.ambiguous_min_af, False))
            cb_ = cleaned("bcf", a.ambiguous_min_af, True)
            cg_ = cleaned("gatk", a.ambiguous_min_af, True)
            row["D_consenso_2_llamadores"] = len({k for k in cb_ if k in cg_ and cb_[k] == cg_[k]})
            row["compartidos_B_bcf_gatk"] = len({k for k in res[("bcf", "B")][0] if k in res[("gatk", "B")][0]})
        row["sitios_quitados_por_mascara"] = A_b - B_b
        row["sitios_ambiguos_ignorados"] = B_b - C_b
        rows.append(row)
        sens[row["par"]] = {f: len(cleaned("bcf", f, False)) for f in (0.0, 0.2, 0.3, 0.4, 0.5, 0.6)}

        if a.check_against_pairs:
            for tag, fn in (("bcf", f"{d}/pairs/{sa}_vs_{sb}.snp_distance.tsv"), ("gatk", f"{d}/pairs/{sa}_vs_{sb}.gatk_snp_distance.tsv")):
                if os.path.isfile(fn):
                    with open(fn) as fh:
                        fh.readline()
                        pipe = int(fh.readline().split("\t")[3])
                    mine = row["B_bcftools_con_mascara"] if tag == "bcf" else row.get("B_gatk_con_mascara")
                    print(f"  comprobación {sa}_vs_{sb} [{tag}]: pipeline={pipe}  este script={mine}  {'OK' if pipe == mine else '*** DIFIERE ***'}")

    cols = list(rows[0].keys())
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print(f"\nTabla escrita en {a.out}\n")
    w = max(len(r["par"]) for r in rows)
    print(f"{'pareja':{w}}  {'A cruda':>8} {'B máscara':>9} {'C sin amb.':>10} {'D consenso':>10}   (GATK: A / B / C)")
    for r in rows:
        g = f"{r.get('A_gatk_cruda','-')} / {r.get('B_gatk_con_mascara','-')} / {r.get('C_gatk_sin_ambiguos','-')}"
        print(f"{r['par']:{w}}  {r['A_bcftools_cruda']:>8} {r['B_bcftools_con_mascara']:>9} {r['C_bcftools_sin_ambiguos']:>10} {r.get('D_consenso_2_llamadores','-'):>10}   {g}")
    print("\nSensibilidad de C (BCFtools) al AF mínimo de la otra muestra para llamar ambiguo un sitio:")
    print(f"{'pareja':{w}}  " + "  ".join(f"≥{f:.1f}" for f in next(iter(sens.values()))))
    for par, v in sens.items():
        print(f"{par:{w}}  " + "  ".join(f"{n:>4}" for n in v.values()))


if __name__ == "__main__":
    main()
