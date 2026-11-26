#!/usr/bin/env python3
"""
ANEXO (fuera del pipeline): cuántos SNP FALSOS produce cada regla de distancia.

Idea: las lecturas de UNA muestra se reparten al azar en dos mitades que no comparten
ninguna lectura. Las dos mitades son el mismo genoma, así que toda diferencia entre ellas
es error del método. Se mapea cada mitad igual que en la fase 2 y se cuentan las diferencias
con las mismas reglas del informe:

  A  cruda            (sin máscara de motivos de metilación)
  B  con máscara      (excluye GATC y CC[AT]GG)
  C  sin ambiguos     (B, ignorando posiciones con la misma variante por debajo de min-af)

Uso:
  python3 prueba_mitades.py --fastq SRR9987851.clean.fastq.gz \\
      --ref-dir RUTA/core_snp/ref_GCF_000008865.2 --reps 3 --threads 4

Al terminar escribe también informe_prueba_mitades.html. Para generar solo el informe a partir de una
ejecución ya hecha (sin repetir el análisis):
  python3 prueba_mitades.py --solo-informe --outdir anexos/salida_mitades --sample SRR9987851

Requisitos: minimap2, samtools, bcftools, mosdepth, python3. Necesita distancias_comparadas.py
(en esta misma carpeta o en ../bin). No modifica nada del estudio: escribe solo en --outdir.

Limitación: mide el error aleatorio de UNA secuenciación. No recoge diferencias entre
secuenciaciones distintas (otra tanda, otro basecaller); para eso haría falta un duplicado
técnico secuenciado aparte.
"""
import argparse
import csv
import glob
import gzip
import html as _html
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _cand in (HERE, HERE.parent / "bin"):
    if (_cand / "distancias_comparadas.py").is_file():
        sys.path.insert(0, str(_cand))
        break
try:
    import distancias_comparadas as dc
except ImportError:      # solo es imprescindible para analizar; --solo-informe no lo necesita
    dc = None


def opn(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def sh(cmd, log=None):
    """Ejecuta una tubería de shell con pipefail; si falla, para con el mensaje de error."""
    full = f"set -euo pipefail; {cmd}"
    r = subprocess.run(["bash", "-c", full], capture_output=True, text=True)
    if log:
        Path(log).write_text((r.stdout or "") + (r.stderr or ""))
    if r.returncode != 0:
        tail = (r.stderr or r.stdout).strip().splitlines()[-5:]
        sys.exit(f"ERROR ejecutando: {cmd[:120]}\n" + "\n".join(tail))


def count_bases(fastq):
    reads = bases = 0
    with opn(fastq) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            reads += 1
            bases += len(seq)
    return reads, bases


def split_fastq(fastq, out1, out2, p, rng):
    """Cada lectura va a la mitad 1 con prob. p, a la mitad 2 con prob. p, o se descarta (1-2p)."""
    n1 = n2 = b1 = b2 = 0
    with opn(fastq) as fh, gzip.open(out1, "wt", compresslevel=1) as o1, gzip.open(out2, "wt", compresslevel=1) as o2:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline()
            pl = fh.readline()
            q = fh.readline()
            u = rng.random()
            if u < p:
                o1.write(h + s + pl + q)
                n1 += 1
                b1 += len(s.strip())
            elif u < 2 * p:
                o2.write(h + s + pl + q)
                n2 += 1
                b2 += len(s.strip())
    return (n1, b1), (n2, b2)


def map_and_call(fq, ref, prefix, a, threads):
    """Mismos comandos que run_phase2_legacy.sh."""
    bam = f"{prefix}.sorted.bam"
    sh(f"minimap2 -ax map-ont -t {threads} '{ref}' '{fq}' 2>'{prefix}.minimap2.log' | samtools sort -@ {threads} -o '{bam}' -")
    sh(f"samtools index '{bam}'")
    sh(f"mosdepth --by 1 -Q {a.min_mapq} --quantize '0:{a.min_dp}:1000000:' '{prefix}' '{bam}'", log=f"{prefix}.mosdepth.log")
    sh(f"zcat '{prefix}.quantized.bed.gz' | awk -v d={a.min_dp} -v OFS='\\t' '$4==d\":1000000\"{{print $1,$2,$3}}' > '{prefix}.callable.bed'")
    sh(f"bcftools mpileup -Ou --threads {threads} -a FORMAT/AD,FORMAT/DP -q {a.min_mapq} -Q {a.min_bq} -d 400 -f '{ref}' '{bam}' "
       f"| bcftools call -Ou -m -v --ploidy 1 | bcftools norm -Ou -f '{ref}' | bcftools sort -Oz -o '{prefix}.vcf.gz'")
    sh(f"bcftools index -t '{prefix}.vcf.gz'")
    depth = float("nan")
    try:
        for ln in open(f"{prefix}.mosdepth.summary.txt"):
            f = ln.split("\t")
            if f[0] == "total":
                depth = float(f[3])
    except OSError:
        pass
    if not a.keep_bam:
        for ext in (".sorted.bam", ".sorted.bam.bai"):
            try:
                os.remove(prefix + ext)
            except OSError:
                pass
    return f"{prefix}.vcf.gz", f"{prefix}.callable.bed", depth


def evaluate(v1, v2, cal1, cal2, mask_no_motif, mask_motif, a):
    inter = dc.intersect(dc.read_bed(cal1), dc.read_bed(cal2))
    shared = {"A": dc.subtract(inter, mask_no_motif), "B": dc.subtract(inter, mask_motif)}
    res, sites = {}, {}
    for lab in ("A", "B"):
        idx = dc.index(shared[lab])
        c1, r1 = dc.read_calls(v1, idx, a.min_dp, a.min_af)
        c2, r2 = dc.read_calls(v2, idx, a.min_dp, a.min_af)
        res[lab] = (dc.differences(c1, c2), dc.rej_index(r1), dc.rej_index(r2), c1, c2)
        sites[lab] = len(set(c1) | set(c2))
    diffs, r1, r2, c1, c2 = res["B"]
    keepC = {}
    for key, (who, alt) in diffs.items():
        if who == "AMBAS" or not dc.weak_evidence([r2 if who == "A" else r1], key, alt, a.ambiguous_min_af):
            keepC[key] = (who, alt)
    return dict(A=len(res["A"][0]), B=len(diffs), C=len(keepC), call_bp_A=dc.bp(shared["A"]), call_bp_B=dc.bp(shared["B"]),
                variant_sites_B=sites["B"]), keepC, c1, c2


def _esc(x):
    return _html.escape(str(x))


def _ver(cmd):
    try:
        r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, timeout=20)
        return ((r.stdout or r.stderr).strip().splitlines() or ["?"])[0]
    except Exception:
        return "no registrada"


def write_html(out, rows, params, falsos):
    """Informe HTML autocontenido con el resultado de la prueba."""
    n = len(rows)
    mean = {k: statistics.mean(r[k] for r in rows) for k in ("A", "B", "C")}
    mx = max(max(mean.values()), 1)

    def fmt(v):
        return f"{v:.0f}" if float(v).is_integer() else f"{v:.1f}"

    def width(v):
        return 100.0 * math.log10(v + 1) / math.log10(mx + 1) if mx > 0 else 0

    bars = ""
    for k, nombre, color in (("A", "A · cruda (sin máscara de motivos)", "#b45309"),
                             ("B", "B · con máscara de motivos", "#0369a1"),
                             ("C", "C · B sin sitios ambiguos", "#15803d")):
        v = mean[k]
        bars += (f'<div class="barrow"><div class="barlab">{_esc(nombre)}</div>'
                 f'<div class="bartrack"><div class="bar" style="width:{max(width(v), 0.6):.1f}%;background:{color}"></div></div>'
                 f'<div class="barval">{fmt(v)}</div></div>')

    trs = ""
    for r in rows:
        trs += (f"<tr><td>{r['rep']}</td><td>{_esc(r['depth_h1'])} / {_esc(r['depth_h2'])}×</td>"
                f"<td>{int(r['bases_h1']) / 1e6:.0f} / {int(r['bases_h2']) / 1e6:.0f} Mb</td>"
                f"<td>{int(r['call_bp_B']) / 1e6:.2f} Mb</td><td>{_esc(r['variant_sites_B'])}</td>"
                f"<td><b>{r['A']}</b></td><td><b>{r['B']}</b></td><td><b>{r['C']}</b></td></tr>")
    if n > 1:
        trs += (f"<tr class='sum'><td>media</td><td></td><td></td><td></td><td></td>"
                f"<td><b>{fmt(mean['A'])}</b></td><td><b>{fmt(mean['B'])}</b></td><td><b>{fmt(mean['C'])}</b></td></tr>")

    frases = []
    if mean["A"] > 0:
        frases.append(f"La máscara de motivos de metilación elimina el {100 * (1 - mean['B'] / mean['A']):.0f} % de los falsos SNP "
                      f"({fmt(mean['A'])} → {fmt(mean['B'])}).")
    if mean["B"] > 0:
        frases.append(f"Ignorar los sitios ambiguos elimina el {100 * (1 - mean['C'] / mean['B']):.0f} % de los que quedan "
                      f"({fmt(mean['B'])} → {fmt(mean['C'])}).")
    if all(r["C"] == 0 for r in rows):
        frases.append(f"Con la regla C no se observó ningún falso SNP en {n} réplica{'s' if n != 1 else ''}. Eso no prueba que la tasa "
                      f"sea cero: como orientación (regla de los tres, aproximación de Poisson), con 0 observados en {n} comparación"
                      f"{'es' if n != 1 else ''} no se descarta, con un 95 % de confianza, una media de hasta ~{3.0 / n:.1f} falsos SNP por comparación.")
    else:
        frases.append(f"Con la regla C quedan de media {mean['C']:.1f} falsos SNP por comparación (mín. {min(r['C'] for r in rows)}, "
                      f"máx. {max(r['C'] for r in rows)}).")
    resumen_html = "".join(f"<li>{_esc(f)}</li>" for f in frases)

    if falsos:
        ftr = "".join(f"<tr><td>{_esc(f['rep'])}</td><td>{_esc(f['chrom'])}</td><td>{_esc(f['pos'])}</td><td>{_esc(f['mitad_con_alt'])}</td>"
                      f"<td>{_esc(f['alt'])}</td><td>{_esc(f['af_en_esa_mitad'])}</td></tr>" for f in falsos)
        falsos_html = ("<table><tr><th>Réplica</th><th>Cromosoma</th><th>Posición</th><th>Mitad</th><th>Alt</th><th>AF</th></tr>" + ftr + "</table>")
    else:
        falsos_html = "<p>Ninguno: con la regla C no queda ninguna diferencia entre las mitades.</p>"

    pr = "".join(f"<tr><td>{_esc(k)}</td><td>{_esc(v)}</td></tr>" for k, v in params.items())
    css = ("body{font-family:system-ui,Segoe UI,Arial,sans-serif;margin:0;background:#f3f7fa;color:#17303d;line-height:1.5}"
           "main{max-width:1000px;margin:0 auto;padding:24px}header{background:linear-gradient(90deg,#0b4f6c,#0b7aa6);color:#fff;padding:22px 24px}"
           "header h1{margin:0;font-size:24px}header p{margin:4px 0 0;opacity:.9}"
           "section{background:#fff;border:1px solid #d6e3ea;border-radius:12px;padding:18px 22px;margin:16px 0}"
           "h2{margin:0 0 10px;font-size:18px;color:#0b4f6c}table{border-collapse:collapse;width:100%;font-size:14px}"
           "th,td{padding:7px 10px;border-bottom:1px solid #e3edf2;text-align:left;vertical-align:top}th{background:#eaf5fb;color:#143e5b}"
           "tr.sum td{background:#f6fafc}.muted{color:#5d7685;font-size:13px}.notice{background:#fff7e6;border:1px solid #f3d9a0;border-radius:8px;padding:10px 14px;font-size:14px}"
           ".barrow{display:flex;align-items:center;gap:12px;margin:8px 0}.barlab{width:290px;font-size:14px}.bartrack{flex:1;background:#e8f0f4;border-radius:6px;height:22px}"
           ".bar{height:22px;border-radius:6px}.barval{width:70px;font-weight:700;text-align:right}ul{margin:6px 0 6px 20px}code{background:#eef4f7;padding:1px 5px;border-radius:4px}"
           "@media (prefers-color-scheme:dark){body{background:#0f1a20;color:#dbe8ee}section{background:#16252d;border-color:#274352}"
           "th{background:#1d3340;color:#cfe3ee}td{border-color:#274352}h2{color:#7cc4e3}.notice{background:#3a2f12;border-color:#6b5a22}.bartrack{background:#223742}code{background:#223742}tr.sum td{background:#1a2d37}}")
    doc = f"""<!doctype html><html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Prueba de mitades: falsos SNP por regla</title><style>{css}</style></head><body>
<header><h1>Prueba de mitades: falsos SNP de cada regla de distancia</h1>
<p>Muestra: {_esc(params.get('muestra', '—'))} · generado el {_esc(params.get('fecha', ''))}</p></header><main>
<section><h2>Qué mide esta prueba</h2>
<p>Las lecturas de una única muestra se reparten al azar en dos mitades que no comparten ninguna lectura. Las dos mitades son <b>el mismo genoma</b>,
así que <b>toda diferencia entre ellas es un falso SNP</b> producido por el método. Se mapea cada mitad y se llaman variantes con los mismos comandos y
parámetros que la fase 2 del pipeline, y se cuentan las diferencias con las tres reglas del informe.</p>
<p class="muted">A: sin máscara de motivos (sí repeticiones, profagos y homopolímeros). B: además se excluyen los sitios GATC y CC[AT]GG de la especie, estén
metilados o no. C: B ignorando las posiciones donde la otra mitad lleva la misma variante con AF por debajo del umbral.</p></section>
<section><h2>Resultado</h2>
<table><tr><th>Réplica</th><th>Profundidad (mitad 1 / 2)</th><th>Bases (mitad 1 / 2)</th><th>Región comparable</th><th>Posiciones con variante</th>
<th>A cruda</th><th>B máscara</th><th>C sin ambiguos</th></tr>{trs}</table>
<p class="muted">«Posiciones con variante»: sitios de la región comparable donde alguna mitad llama una variante frente a la referencia (verdaderas y falsas).</p>
<h2 style="margin-top:16px">Falsos SNP por regla{" (media de " + str(n) + " réplicas)" if n > 1 else ""}</h2>{bars}
<p class="muted">Escala logarítmica (log10 de n+1), para que se vea la diferencia entre cifras muy distintas. El número de la derecha es el valor real.</p>
<ul>{resumen_html}</ul></section>
<section><h2>Cómo leerlo y sus límites</h2><ul>
<li>Mide el <b>error aleatorio de una sola secuenciación</b>. No recoge el ruido entre secuenciaciones distintas (otra tanda, otro basecaller), que puede ser mayor.</li>
<li>Con {n} réplica{'s' if n != 1 else ''} de una muestra, el resultado es un orden de magnitud, no una tasa precisa.</li>
<li>No mide la <b>sensibilidad</b>: no hay diferencias reales conocidas en esta prueba, así que no dice cuántas diferencias verdaderas puede ocultar la regla C.</li>
<li>Solo usa BCFtools; no cubre la columna D (consenso con GATK).</li>
<li>Los umbrales (AF ≥ {_esc(params.get('min_af', ''))}, suelo de ambiguos {_esc(params.get('ambiguous_min_af', ''))}) son los del pipeline; el suelo de ambiguos es una elección propia y no está calibrado de forma independiente.</li></ul></section>
<section><h2>Falsos SNP que quedan con la regla C</h2>{falsos_html}</section>
<section><h2>Método y parámetros</h2><table>{pr}</table>
<p class="muted">Mapeo: <code>minimap2 -ax map-ont</code>; regiones comparables con <code>mosdepth</code>; variantes con <code>bcftools mpileup | call -m -v --ploidy 1 | norm</code>, igual que <code>run_phase2_legacy.sh</code>.</p></section>
</main></body></html>"""
    path = Path(out) / "informe_prueba_mitades.html"
    path.write_text(doc, encoding="utf-8")
    return path


def load_results(out):
    rows = []
    with open(Path(out) / "resumen_prueba_mitades.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in ("rep", "bases_h1", "bases_h2", "call_bp_A", "call_bp_B", "variant_sites_B", "A", "B", "C"):
                r[k] = int(r[k])
            rows.append(r)
    falsos = []
    for p in sorted(glob.glob(str(Path(out) / "falsos_C_rep*.tsv"))):
        rep = Path(p).stem.replace("falsos_C_rep", "")
        with open(p) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r["rep"] = rep
                falsos.append(r)
    return rows, falsos


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq")
    ap.add_argument("--ref-dir", help="carpeta ref_<ACC> del estudio (FASTA y máscaras)")
    ap.add_argument("--outdir", default="prueba_mitades_out")
    ap.add_argument("--target-bases", type=int, default=412_000_000,
                    help="bases por mitad (defecto 412 Mb, ~75x de un genoma de 5,5 Mb)")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-af", type=float, default=0.80)
    ap.add_argument("--min-mapq", type=int, default=30)
    ap.add_argument("--min-bq", type=int, default=5)
    ap.add_argument("--ambiguous-min-af", type=float, default=0.30)
    ap.add_argument("--keep-bam", action="store_true")
    ap.add_argument("--sample", help="nombre de la muestra para el informe (por defecto, el del FASTQ)")
    ap.add_argument("--solo-informe", action="store_true", help="genera el HTML a partir de --outdir sin repetir el análisis")
    a = ap.parse_args()

    if a.solo_informe:
        out = Path(a.outdir)
        if not (out / "resumen_prueba_mitades.tsv").is_file():
            sys.exit(f"ERROR: no encuentro {out}/resumen_prueba_mitades.tsv")
        rows, falsos = load_results(out)
        pj = out / "parametros.json"
        if pj.is_file():
            params = json.loads(pj.read_text())
        else:
            params = {"muestra": a.sample or "(no indicada)", "fecha": datetime.now().strftime("%Y-%m-%d %H:%M"), "min_dp": a.min_dp, "min_af": a.min_af,
                      "min_mapq": a.min_mapq, "min_bq": a.min_bq, "ambiguous_min_af": a.ambiguous_min_af,
                      "nota": "la ejecución original no guardó sus parámetros: se muestran los valores por defecto del script"}
        if a.sample:
            params["muestra"] = a.sample
        print(f"Informe: {write_html(out, rows, params, falsos)}")
        return
    if not a.fastq or not a.ref_dir:
        sys.exit("ERROR: indica --fastq y --ref-dir (o usa --solo-informe)")
    if dc is None:
        sys.exit("ERROR: no encuentro distancias_comparadas.py (debe estar junto a este script o en ../bin)")

    for tool in ("minimap2", "samtools", "bcftools", "mosdepth"):
        if not shutil.which(tool):
            sys.exit(f"ERROR: falta {tool} en el PATH (activa el entorno donde está instalado)")

    rd = Path(a.ref_dir)
    fas = [p for p in glob.glob(str(rd / "*.fasta")) if not p.endswith(".raw.fasta")]
    if len(fas) != 1:
        sys.exit(f"ERROR: se esperaba un único FASTA de referencia en {rd} y hay {len(fas)}")
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ref = out / "referencia.fasta"
    shutil.copy(fas[0], ref)
    sh(f"samtools faidx '{ref}'")
    masks = {n: dc.read_bed(dc.find_one(str(rd / f"*.{n}_mask.bed"))) for n in ("homopolymer", "repeat", "prophage", "methylation_motif")}
    mask_no_motif = dc.union(masks["homopolymer"], masks["repeat"], masks["prophage"])
    mask_motif = dc.union(mask_no_motif, masks["methylation_motif"])

    print(f"Contando bases de {a.fastq} ...", flush=True)
    n_reads, total_bases = count_bases(a.fastq)
    p = a.target_bases / total_bases
    print(f"  {n_reads} lecturas, {total_bases} bases; cada mitad tomará ~{a.target_bases} bases (p={p:.3f})", flush=True)
    if 2 * p > 1.0:
        sys.exit(f"ERROR: no hay bases suficientes para dos mitades de {a.target_bases} (total {total_bases}). Baja --target-bases.")

    rows = []
    for rep in range(1, a.reps + 1):
        print(f"\n== Réplica {rep}/{a.reps} ==", flush=True)
        rng = random.Random(a.seed * 1000 + rep)
        h1, h2 = out / f"rep{rep}_h1.fastq.gz", out / f"rep{rep}_h2.fastq.gz"
        (n1, b1), (n2, b2) = split_fastq(a.fastq, h1, h2, p, rng)
        print(f"  mitad 1: {n1} lecturas / {b1} bases | mitad 2: {n2} lecturas / {b2} bases", flush=True)
        v, c, d = {}, {}, {}
        for k, fq in (("h1", h1), ("h2", h2)):
            print(f"  mapeando y llamando {k} ...", flush=True)
            v[k], c[k], d[k] = map_and_call(fq, ref, str(out / f"rep{rep}_{k}"), a, a.threads)
            os.remove(fq)
        r, keepC, c1, c2 = evaluate(v["h1"], v["h2"], c["h1"], c["h2"], mask_no_motif, mask_motif, a)
        r.update(rep=rep, bases_h1=b1, bases_h2=b2, depth_h1=round(d["h1"], 1), depth_h2=round(d["h2"], 1))
        rows.append(r)
        with open(out / f"falsos_C_rep{rep}.tsv", "w") as fh:
            fh.write("chrom\tpos\tmitad_con_alt\talt\taf_en_esa_mitad\n")
            for (chrom, pos0), (who, alt) in sorted(keepC.items()):
                src = c1 if who == "A" else c2
                af = src.get((chrom, pos0), (None, None, None, None))[3]
                fh.write(f"{chrom}\t{pos0 + 1}\t{who}\t{alt}\t{'' if af is None else round(af, 3)}\n")
        print(f"  falsos SNP -> A: {r['A']} | B: {r['B']} | C: {r['C']}   (profundidad {r['depth_h1']}x / {r['depth_h2']}x)", flush=True)

    cols = ["rep", "bases_h1", "bases_h2", "depth_h1", "depth_h2", "call_bp_A", "call_bp_B", "variant_sites_B", "A", "B", "C"]
    with open(out / "resumen_prueba_mitades.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    params = {"muestra": a.sample or Path(a.fastq).name.split(".")[0], "fecha": datetime.now().strftime("%Y-%m-%d %H:%M"),
              "fastq": Path(a.fastq).name, "lecturas": n_reads, "bases_totales": total_bases, "bases_por_mitad": a.target_bases,
              "réplicas": a.reps, "semilla": a.seed, "hilos": a.threads, "min_dp": a.min_dp, "min_af": a.min_af, "min_mapq": a.min_mapq,
              "min_bq": a.min_bq, "ambiguous_min_af": a.ambiguous_min_af, "referencia": Path(fas[0]).name,
              "minimap2": _ver("minimap2 --version"), "samtools": _ver("samtools --version | head -1"),
              "bcftools": _ver("bcftools --version | head -1"), "mosdepth": _ver("mosdepth --version")}
    (out / "parametros.json").write_text(json.dumps(params, ensure_ascii=False, indent=1))
    _, falsos = load_results(out)
    informe = write_html(out, rows, params, falsos)

    print("\n================ RESUMEN (todas las diferencias son falsas: las mitades son el mismo genoma) ================")
    print(f"{'réplica':>8} {'prof.':>11} {'posiciones con variante':>24} {'A cruda':>8} {'B máscara':>10} {'C sin ambig.':>13}")
    for r in rows:
        print(f"{r['rep']:>8} {str(r['depth_h1'])+'/'+str(r['depth_h2']):>11} {r['variant_sites_B']:>24} {r['A']:>8} {r['B']:>10} {r['C']:>13}")
    if len(rows) > 1:
        for lab in ("A", "B", "C"):
            v = [r[lab] for r in rows]
            print(f"  media {lab}: {statistics.mean(v):.1f}  (mín {min(v)}, máx {max(v)})")
    mb = statistics.mean(r["call_bp_B"] for r in rows) / 1e6
    print(f"\nRegión comparable (con máscara de motivos): {mb:.2f} Mb")
    print(f"Resultados en {out}/ (resumen_prueba_mitades.tsv y falsos_C_rep*.tsv)")
    print(f"Informe HTML: {informe}")


if __name__ == "__main__":
    main()
