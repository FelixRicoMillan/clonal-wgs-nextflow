#!/usr/bin/env python3
"""
ANEXO (fuera del pipeline): resumen interactivo de la validación de clonalidad.

Lee las salidas de un estudio (distancias, QC, VCF) y los resultados de las pruebas
de mitades y de diferencias_vs_falsos.py, y escribe UN HTML autocontenido (sin red,
se abre con doble clic) con:
  - la matriz de distancias entre aislados, con las reglas A, B, C y D;
  - el ruido medido en las pruebas de mitades frente a lo observado entre aislados;
  - el efecto de subir el corte de fracción de lecturas (AF);
  - qué diferencias de la regla C coinciden con falsos SNP conocidos;
  - los límites del análisis.
Todas las cifras salen de los ficheros del estudio; al repetir un estudio se regenera.

Uso (desde la carpeta del proyecto):
  python3 anexos/resumen_clonalidad.py --estudio results/nextflow_runs/<estudio> \\
      --titulo "brote de E. coli O157:H7" --grupo brote=SRR7477813,SRR9987849,SRR9987850,SRR9987851

Sin --grupo, agrupa las muestras con distancia C <= --umbral-cluster (por defecto 5).
No modifica nada del estudio: solo escribe en --out.
"""
import argparse
import csv
import glob
import itertools
import json
import os
import re
import statistics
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
except ImportError:
    dc = None


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_len(path):
    n = 0
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith(">"):
                n += len(ln.strip())
    return n


def vcf_at(path, wanted):
    """Registros de un VCF en unas posiciones: {(chrom,pos1): (ref, alt, dp, alt_depth)}."""
    out = {}
    with dc.opn(str(path)) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            key = (f[0], int(f[1]))
            if key in wanted:
                gt, dp, ad = dc.parse_sample(f[8], f[9])
                alts = f[4].split(",")
                if gt and gt <= len(alts):
                    out[key] = (f[3].upper(), alts[gt - 1].upper(), dp, ad[gt] if len(ad) > gt else None)
    return out


def counts_at(ref_dir, sa, sb, masks, thr, a, cache):
    """(diferencias B, diferencias C) entre dos muestras con un corte de AF."""
    key = (sa, sb)
    if key not in cache:
        cal = {s: cache.setdefault(("cal", s), dc.read_bed(f"{ref_dir}/{s}/{s}.callable.bed")) for s in key}
        cache[key] = dc.index(dc.subtract(dc.intersect(cal[sa], cal[sb]), masks))
    idx = cache[key]
    ca, ra = dc.read_calls(f"{ref_dir}/{sa}/{sa}.vcf.gz", idx, a.min_dp, thr)
    cb, rb = dc.read_calls(f"{ref_dir}/{sb}/{sb}.vcf.gz", idx, a.min_dp, thr)
    diffs = dc.differences(ca, cb)
    ria, rib = dc.rej_index(ra), dc.rej_index(rb)
    c = [k for k, (w, alt) in diffs.items()
         if w == "AMBAS" or not dc.weak_evidence([rib if w == "A" else ria], k, alt, a.ambiguous_min_af)]
    return len(diffs), len(c)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--estudio", required=True, help="carpeta del estudio (results/nextflow_runs/<estudio>)")
    ap.add_argument("--ref-dir", help="carpeta ref_<ACC> (por defecto, la de selected_reference.tsv)")
    ap.add_argument("--mitades", default="anexos/salida_mitades*", help="patrón de las carpetas de pruebas de mitades")
    ap.add_argument("--muestras-mitades", help="CARPETA=ID,... para carpetas de mitades que no guardaron parametros.json")
    ap.add_argument("--falsos-dir", default="anexos/diferencias_vs_falsos", help="salida de diferencias_vs_falsos.py")
    ap.add_argument("--out", default="anexos/resumen_clonalidad")
    ap.add_argument("--titulo", default="estudio de clonalidad")
    ap.add_argument("--grupo", help="NOMBRE=ID1,ID2,... muestras que forman el grupo (p. ej. el brote)")
    ap.add_argument("--etiquetas", help="ID=texto,ID=texto (p. ej. SRR7477813=caso D)")
    ap.add_argument("--umbral-cluster", type=int, default=5)
    ap.add_argument("--cortes", nargs="*", default=["0.80", "0.90", "0.95"])
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-af", type=float, default=0.80)
    ap.add_argument("--ambiguous-min-af", type=float, default=0.30)
    ap.add_argument("--incluir-control", action="store_true")
    ap.add_argument("--sin-cortes", action="store_true", help="no recalcula el efecto del corte de AF (más rápido)")
    a = ap.parse_args()
    if dc is None:
        sys.exit("ERROR: no encuentro distancias_comparadas.py (debe estar junto a este script o en ../bin)")

    est = Path(a.estudio)
    outs = est / "outputs"
    core = outs / "phase2" / "core_snp"
    if a.ref_dir:
        ref = Path(a.ref_dir)
    else:
        sel = read_tsv(core / "selected_reference.tsv")
        ref = core / f"ref_{sel[0]['accession']}"
    if not ref.is_dir():
        sys.exit(f"ERROR: no existe {ref}")
    fuentes = {}

    def src(seccion, *paths):
        fuentes.setdefault(seccion, [])
        for p in paths:
            if str(p) not in fuentes[seccion]:
                fuentes[seccion].append(str(p))

    # ---- muestras y grupos
    tsv = ref / "distancias_comparadas.tsv"
    if not tsv.is_file():
        sys.exit(f"ERROR: falta {tsv}. Ejecuta la fase 2 del estudio (o la opción 5 del menú).")
    filas = read_tsv(tsv)
    src("Distancias", tsv)
    todas = sorted({s for r in filas for s in r["par"].split("_vs_")})
    muestras = [s for s in todas if a.incluir_control or not s.endswith("_CONTROL")]
    parejas = []
    for r in filas:
        sa, sb = r["par"].split("_vs_")
        if sa in muestras and sb in muestras:
            parejas.append((sa, sb, r))

    def num(x):
        return int(float(x)) if x not in (None, "", "NA") else None

    nombre_grupo = "grupo"
    if a.grupo:
        nombre_grupo, ids = a.grupo.split("=", 1)
        grupo = [s for s in ids.split(",") if s in muestras]
        falt = [s for s in ids.split(",") if s not in muestras]
        if falt:
            print(f"AVISO: muestras del grupo que no están en el estudio: {', '.join(falt)}")
    else:
        padre = {s: s for s in muestras}

        def raiz(x):
            while padre[x] != x:
                x = padre[x]
            return x
        for sa, sb, r in parejas:
            if num(r["C_bcftools_sin_ambiguos"]) <= a.umbral_cluster:
                padre[raiz(sa)] = raiz(sb)
        comps = {}
        for s in muestras:
            comps.setdefault(raiz(s), []).append(s)
        mayor = max(comps.values(), key=len)
        grupo = mayor if len(mayor) > 1 else []
        print(f"Grupo detectado con C <= {a.umbral_cluster}: {', '.join(grupo) or 'ninguno'}")
    orden = sorted(grupo) + sorted(s for s in muestras if s not in grupo)

    cortas = {s: s[-3:] for s in muestras}
    if len(set(cortas.values())) < len(muestras):
        cortas = {s: s for s in muestras}
    etiq = {}
    if a.etiquetas:
        for tr in a.etiquetas.split(","):
            if "=" in tr:
                k, v = tr.split("=", 1)
                etiq[k.strip()] = v.strip()

    # ---- genoma y profundidad
    fas = [p for p in glob.glob(str(ref / "*.fasta")) if not p.endswith(".raw.fasta")]
    genoma = fasta_len(fas[0]) if fas else 5_500_000
    bases = {}
    for s in muestras:
        q = outs / "phase1" / f"{s}.qc.tsv"
        if q.is_file():
            bases[s] = int(float(read_tsv(q)[0]["bases"]))
            src("Profundidad", q)
    prof = {s: bases[s] / genoma for s in bases}

    # ---- pruebas de mitades
    ruido = []
    asig = {}
    if a.muestras_mitades:
        for tr in a.muestras_mitades.split(","):
            if "=" in tr:
                k, v = tr.split("=", 1)
                asig[k.strip()] = v.strip()
    for carpeta in sorted(glob.glob(a.mitades)):
        rs = Path(carpeta) / "resumen_prueba_mitades.tsv"
        if not rs.is_file():
            continue
        pj = Path(carpeta) / "parametros.json"
        muestra = None
        if pj.is_file():
            muestra = json.loads(pj.read_text()).get("muestra")
        muestra = asig.get(Path(carpeta).name, muestra)
        if not muestra:
            m = re.search(r"(SRR|ERR|DRR)\d+", Path(carpeta).name)
            muestra = m.group(0) if m else None
        corta = cortas.get(muestra, (muestra or Path(carpeta).name)[-3:])
        for r in read_tsv(rs):
            d = (float(r["depth_h1"]) + float(r["depth_h2"])) / 2
            ruido.append({"carpeta": Path(carpeta).name, "muestra": muestra, "corta": corta, "rep": int(r["rep"]), "prof": round(d, 2),
                          "A": int(r["A"]), "B": int(r["B"]), "C": int(r["C"])})
        src("Ruido (pruebas de mitades)", rs)
    for t in ruido:
        t["prueba"] = f"{t['corta']} · mitades a ~{round(t['prof'])}×"

    # ---- parejas
    lab = lambda s: cortas[s]
    pares = []
    ordpos = {s: i for i, s in enumerate(orden)}
    for sa, sb, r in parejas:
        x, y = sorted((sa, sb), key=lambda s: ordpos[s])
        ing, ine = x in grupo, y in grupo
        tipo = "dentro" if ing and ine else ("contra" if ing or ine else "resto")
        pm = min(prof[x], prof[y]) if x in prof and y in prof else None
        p = {"par": f"{lab(x)} vs {lab(y)}", "a": x, "b": y, "tipo": tipo, "A": num(r["A_bcftools_cruda"]),
             "B": num(r["B_bcftools_con_mascara"]), "C": num(r["C_bcftools_sin_ambiguos"]),
             "D": num(r["D_consenso_2_llamadores"]), "prof_min": round(pm) if pm else None}
        # ruido medido a profundidad comparable (de la mitad a la misma)
        if pm:
            cerca = [t for t in ruido if 0.5 * pm <= t["prof"] <= pm]
            p["ruido_ref"] = {k: (max(t[k] for t in cerca) if cerca else None) for k in ("A", "B", "C")}
        pares.append(p)
    pares.sort(key=lambda p: (["dentro", "contra", "resto"].index(p["tipo"]), ordpos[p["a"]], ordpos[p["b"]]))

    # ---- efecto del corte de AF
    cortes = {"valores": [], "variantes": {}, "pares": {}}
    if not a.sin_cortes:
        valores = sorted({f"{float(c):.2f}" for c in a.cortes} | {f"{a.min_af:.2f}"})
        masks = dc.union(*[dc.read_bed(dc.find_one(f"{ref}/*.{n}_mask.bed"))
                           for n in ("homopolymer", "repeat", "prophage", "methylation_motif")])
        cache = {}
        print(f"Recalculando B y C con {len(valores)} cortes de AF ({len(pares)} parejas)...", flush=True)
        for v in valores:
            thr = float(v)
            cortes["pares"][v] = []
            for p in pares:
                b, c = counts_at(ref, p["a"], p["b"], masks, thr, a, cache)
                cortes["pares"][v].append({"par": p["par"], "tipo": p["tipo"], "B": b, "C": c})
                if abs(thr - a.min_af) < 1e-9 and (b != p["B"] or c != p["C"]):
                    print(f"AVISO: {p['par']} recalculado B/C = {b}/{c}, la tabla del estudio dice {p['B']}/{p['C']}")
            cortes["variantes"][v] = {}
            for s in muestras:
                cal = cache.setdefault(("cal", s), dc.read_bed(f"{ref}/{s}/{s}.callable.bed"))
                idx = dc.index(dc.subtract(cal, masks))
                cortes["variantes"][v][s] = len(dc.read_calls(f"{ref}/{s}/{s}.vcf.gz", idx, a.min_dp, thr)[0])
        cortes["valores"] = valores
        src("Corte de AF", *[ref / s / f"{s}.vcf.gz" for s in muestras], *[ref / s / f"{s}.callable.bed" for s in muestras])

    # ---- coincidencias con falsos SNP
    coin = {"disponible": False}
    dif = Path(a.falsos_dir) / "diferencias_C.tsv"
    if dif.is_file():
        rows = read_tsv(dif)
        src("Falsos SNP", dif)
        porpar = {}
        for r in rows:
            sa, sb = r["pareja"].split("_vs_")
            if sa in muestras and sb in muestras:
                porpar.setdefault(frozenset((sa, sb)), []).append(r)
        tabla = []
        for p in pares:
            rs = porpar.get(frozenset((p["a"], p["b"])), [])
            ok = sum(1 for r in rs if r["estado"] == "coincide")
            tabla.append({"par": p["par"], "tipo": p["tipo"], "C": p["C"], "coinciden": ok, "sin_explicar": len(rs) - ok,
                          "desajuste": len(rs) != p["C"]})
        sin = {}
        for r in rows:
            sa, sb = r["pareja"].split("_vs_")
            if r["estado"] == "sin explicar" and sa in grupo and sb in grupo:
                sin.setdefault((r["cromosoma"], int(r["posicion"]), r["alt"]), []).append(
                    f"{lab(sa) if ordpos[sa] < ordpos[sb] else lab(sb)} vs {lab(sb) if ordpos[sa] < ordpos[sb] else lab(sa)}")
        pos = []
        if sin:
            wanted = {(c, p) for c, p, _ in sin}
            reg = {}
            for s in muestras:
                reg[s] = vcf_at(ref / s / f"{s}.vcf.gz", wanted)
            src("Falsos SNP", *[ref / s / f"{s}.vcf.gz" for s in muestras])
            for (c, p, alt), prs in sorted(sin.items(), key=lambda kv: kv[0][1]):
                alts = alt.split("/")
                portan, no, avisos = [], [], []
                for s in orden:
                    rec = reg[s].get((c, p))
                    if rec and rec[1] in alts:
                        af = (rec[3] / rec[2]) if rec[2] and rec[3] is not None else None
                        portan.append({"m": lab(s), "alt": rec[3], "dp": rec[2], "af": round(af, 3) if af is not None else None,
                                       "grupo": s in grupo})
                    else:
                        no.append(lab(s))
                if any(x["dp"] is not None and x["dp"] < 15 for x in portan):
                    avisos.append("profundidad baja (menos de 15 lecturas)")
                if any(x["af"] is not None and x["af"] < a.min_af + 0.05 for x in portan):
                    avisos.append("fracción de lecturas cerca del corte")
                if any(not x["grupo"] for x in portan):
                    avisos.append("también la lleva alguna muestra fuera del grupo")
                pos.append({"pos": p, "alt": alt, "parejas": sorted(set(prs)), "portan": portan, "no_portan": no, "avisos": avisos})
        coin = {"disponible": True, "pares": tabla, "posiciones": pos}

    ms = [{"id": s, "corta": cortas[s], "etiqueta": etiq.get(s, ""), "grupo": s in grupo, "bases": bases.get(s),
           "prof": round(prof[s]) if s in prof else None} for s in orden]
    data = {
        "meta": {"estudio": est.name, "titulo": a.titulo, "referencia": ref.name.replace("ref_", ""), "genoma_pb": genoma,
                 "generado": datetime.now().strftime("%Y-%m-%d %H:%M"), "min_dp": a.min_dp, "min_af": a.min_af,
                 "suelo": a.ambiguous_min_af, "nombre_grupo": nombre_grupo, "hay_d": any(p["D"] is not None for p in pares)},
        "muestras": ms, "pares": pares, "ruido": ruido, "cortes": cortes, "coincidencias": coin,
        "fuentes": [{"seccion": k, "archivos": v} for k, v in fuentes.items()],
    }
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "datos.json").write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")
    html = PLANTILLA.replace("__DATOS__", json.dumps(data, ensure_ascii=False).replace("</", "<\\/"))
    dest = out / "resumen_clonalidad.html"
    dest.write_text(html, encoding="utf-8")
    print(f"Muestras: {len(muestras)} ({len(grupo)} en el grupo) | parejas: {len(pares)} | pruebas de mitades: {len(ruido)}")
    print(f"Resumen: {dest}")


PLANTILLA = r"""<!doctype html>
<html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Resumen de clonalidad</title>
<style>
:root{--bg:#f3f7fa;--panel:#fff;--fg:#17303d;--muted:#5d7685;--line:#d6e3ea;--grid:#e3edf2;--c1:#2a78b5;--c2:#d9822b;--c3:#2f9e6f;--head:#0b4f6c;--pop:#fff}
@media (prefers-color-scheme:dark){:root{--bg:#0f1a20;--panel:#16252d;--fg:#dbe8ee;--muted:#8fa7b4;--line:#274352;--grid:#223742;--c1:#6fb3e6;--c2:#f0a35d;--c3:#5fcf9d;--head:#7cc4e3;--pop:#1d3340}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font-family:system-ui,Segoe UI,Arial,sans-serif;line-height:1.5}
main{max-width:72rem;margin:0 auto;padding:1.5rem;display:flex;flex-direction:column;gap:1.25rem}
h1{font-family:Georgia,'Times New Roman',serif;font-weight:400;font-size:1.9rem;margin:0 0 .4rem;line-height:1.2}
.take{font-size:1.1rem;margin:0 0 .35rem}.num{font-family:Georgia,serif;font-weight:700;font-variant-numeric:tabular-nums}
.note{font-size:.8rem;color:var(--muted);margin:0}
section{background:var(--panel);border:1px solid var(--line);border-radius:12px;padding:1.1rem 1.3rem;display:flex;flex-direction:column;gap:.8rem;min-width:0}
h2{margin:0;font-size:1.1rem;font-weight:600;color:var(--head)}h3{margin:.4rem 0 0;font-size:.95rem}
.seg{display:inline-flex;flex-wrap:wrap;gap:.25rem}
.seg button{font:inherit;font-size:.8rem;padding:.3rem .7rem;border:1px solid var(--line);background:transparent;color:var(--fg);border-radius:8px;cursor:pointer}
.seg button[aria-pressed=true]{background:var(--fg);color:var(--bg);border-color:var(--fg)}
.ctl{display:flex;flex-wrap:wrap;gap:1rem;align-items:center}.chk{display:inline-flex;gap:.4rem;align-items:center;font-size:.8rem;cursor:pointer}
.box{position:relative;min-width:0}.sx{overflow-x:auto}
.matrix{display:grid;gap:3px;min-width:21rem}
.matrix>div{display:flex;flex-direction:column;align-items:center;justify-content:center;min-height:2.7rem;border-radius:6px;font-variant-numeric:tabular-nums;line-height:1.15}
.mh{font-size:.8rem;text-align:center}.mh small{display:block;color:var(--muted);font-size:.65rem;white-space:nowrap}
.cell.empty{opacity:.18;background:var(--line)}
.legend{display:flex;flex-wrap:wrap;gap:.4rem 1rem;font-size:.8rem;color:var(--muted)}.legend span{display:inline-flex;align-items:center;gap:.4rem}
.sw{width:.7rem;height:.7rem;display:inline-block}.sw.r{border-radius:50%}.sw.d{transform:rotate(45deg)}
.grid{stroke:var(--grid);stroke-width:1}.tick,.axt{fill:var(--muted);font-size:11px}
.tip{position:absolute;pointer-events:none;background:var(--pop);border:1px solid var(--line);border-radius:8px;box-shadow:0 4px 14px rgba(0,0,0,.18);padding:.3rem .55rem;font-size:.78rem;z-index:5;max-width:17rem}
.tip .h{color:var(--muted);margin-bottom:.15rem}
.kpi{margin:0;font-size:.9rem}.big{font-family:Georgia,serif;font-size:1.7rem;margin-left:.4rem;font-variant-numeric:tabular-nums}
.bg{display:flex;flex-direction:column;gap:.25rem;margin-bottom:.7rem}.bl{font-size:.9rem}.bl small{color:var(--muted);margin-left:.4rem}
.br{display:grid;grid-template-columns:1.2rem 1fr 2.6rem;gap:.5rem;align-items:center;font-size:.78rem;font-variant-numeric:tabular-nums}
.bt{height:.85rem;background:var(--line);border-radius:4px;overflow:hidden}.bar{height:100%;border-radius:4px}.bv{text-align:right}
table{width:100%;border-collapse:collapse;font-size:.88rem;font-variant-numeric:tabular-nums}
th{text-align:left;font-weight:600;font-size:.78rem;color:var(--muted);border-bottom:1px solid var(--line);padding:.4rem .6rem;white-space:nowrap}
td{padding:.4rem .6rem;border-bottom:1px solid var(--line);vertical-align:top}
ul.lim{margin:0;padding-left:1.1rem;display:flex;flex-direction:column;gap:.4rem}
details{font-size:.8rem;color:var(--muted)}details ul{margin:.3rem 0;padding-left:1.1rem}code{font-size:.75rem}
</style></head><body><main>
<header><h1 id="h1"></h1><p class="take" id="take"></p><p class="note" id="sub"></p></header>
<section id="matriz"><h2>¿Separa el método el grupo del resto?</h2>
<p class="note">Distancia en SNP entre cada pareja de aislados. Cambia de regla para ver cómo se separan; pasa el ratón por una celda para ver todas las reglas.</p>
<div class="seg" id="seg-regla"></div><p class="note" id="desc-regla"></p><div class="box sx" id="matrix-box" style="min-height:8rem"></div></section>
<section id="ruido"><h2>¿Es esa diferencia más que ruido?</h2>
<p class="note" id="ruido-nota"></p>
<div class="ctl"><div class="seg" id="seg-ruido"></div><label class="chk" id="lbl-resto"><input type="checkbox" id="chk-resto"><span></span></label></div>
<div class="legend" id="leg"></div><div class="box" id="noise-box" style="min-height:20rem"></div></section>
<section id="corte"><h2>¿Y si se sube mucho el corte de fracción de lecturas?</h2>
<p class="note">Con Nanopore, las variantes verdaderas rara vez llegan a una fracción de lecturas (AF) alta. Elige un corte y mira qué le pasa a la separación entre el grupo y el resto.</p>
<div class="seg" id="seg-corte"></div><p class="kpi" id="kpi-corte"></p><div class="box" id="corte-box"></div>
<p class="note">B en gris, C en color. Las barras comparten escala entre cortes para poder compararlas.</p></section>
<section id="coinc"><h2>¿Qué diferencias quedan y de dónde vienen?</h2>
<p class="note">Una diferencia de la regla C «coincide» cuando su posición y su alelo ya aparecieron como falso SNP en las pruebas de mitades. El control es el resto de muestras: esa lista no debería explicar sus diferencias.</p>
<div class="sx" id="coinc-box"></div><div id="sin-box"></div></section>
<section id="limites"><h2>Qué no demuestra este análisis</h2><ul class="lim" id="lim"></ul></section>
<section id="fuentes"><h2>De dónde sale cada cifra</h2><p class="note" id="gen"></p><div id="fuentes-box"></div></section>
</main>
<script id="datos" type="application/json">__DATOS__</script>
<script>
(function(){
const D=JSON.parse(document.getElementById('datos').textContent);
const $=id=>document.getElementById(id);
const NS='http://www.w3.org/2000/svg';
const G=D.meta.nombre_grupo;
const REGLAS={A:{t:'A · cruda',d:'Sin la máscara de motivos de metilación; sí se excluyen repeticiones, profagos y homopolímeros.'},
B:{t:'B · con máscara',d:'Además se excluyen los sitios del motivo de la especie (en E. coli, GATC y CC[AT]GG), estén metilados o no.'},
C:{t:'C · sin ambiguos',d:'B ignorando las posiciones donde la otra muestra lleva la misma variante con una fracción de lecturas por debajo del corte.'},
D:{t:'D · consenso',d:'C solo con las diferencias en las que BCFtools y GATK están de acuerdo.'}};
const TIPOS={dentro:'dentro del '+G,contra:G+' frente al resto',resto:'entre muestras fuera del '+G};
const COL={dentro:'var(--c2)',contra:'var(--c3)',resto:'var(--muted)'};
const st={regla:'C',ruido:'C',resto:false,corte:null};
const reglasOK=D.meta.hay_d?['A','B','C','D']:['A','B','C'];
if(D.cortes.valores.length){st.corte=D.cortes.valores.indexOf(D.meta.min_af.toFixed(2))>=0?D.meta.min_af.toFixed(2):D.cortes.valores[0];}
function mk(tag,cls,txt){const e=document.createElement(tag);if(cls)e.className=cls;if(txt!=null)e.textContent=txt;return e;}
function seg(box,opts,cur,fn){box.replaceChildren(...opts.map(([v,l])=>{const b=mk('button',null,l);b.type='button';b.setAttribute('aria-pressed',String(v===cur));b.addEventListener('click',()=>fn(v));return b;}));}
function tip(box,ev,lines){let t=box.querySelector('.tip');if(!t){t=mk('div','tip');box.append(t);}t.replaceChildren(...lines.map((l,i)=>mk('div',i?null:'h',l)));t.hidden=false;
const r=box.getBoundingClientRect();let x=ev.clientX-r.left+12,y=ev.clientY-r.top+12;if(x+t.offsetWidth>r.width)x=Math.max(0,ev.clientX-r.left-t.offsetWidth-12);if(y+t.offsetHeight>r.height)y=Math.max(0,ev.clientY-r.top-t.offsetHeight-12);t.style.left=x+'px';t.style.top=y+'px';}
function untip(box){const t=box.querySelector('.tip');if(t)t.hidden=true;}
const by=(a,t)=>a.filter(p=>p.tipo===t);
const rng=(a,k)=>a.length?[Math.min(...a.map(p=>p[k])),Math.max(...a.map(p=>p[k]))]:null;

function cabecera(){
 $('h1').textContent='Clonalidad con Nanopore: '+D.meta.titulo;
 const din=by(D.pares,'dentro'),con=by(D.pares,'contra');
 const n=D.muestras.filter(m=>m.grupo).length;
 const sp=(t)=>{const s=mk('span','num',t);return s;};
 const take=$('take');take.replaceChildren();
 const add=(...x)=>x.forEach(e=>take.append(typeof e==='string'?document.createTextNode(e):e));
 const rd=rng(din,'C'),rc=rng(con,'C');
 const ent=(r)=>r[0]===r[1]?['a ',sp(r[0])]:['a entre ',sp(r[0]),' y ',sp(r[1])];
 if(rd){add('Las ',sp(n),' muestras del '+G+' quedan ',...ent(rd),' SNP entre sí con la regla C');}
 if(rc){add(rd?'; frente al resto de muestras, ':'Frente al resto de muestras, ',...ent(rc));}
 if(rd||rc)add('. ');
 const con_ref=din.filter(p=>p.ruido_ref&&p.ruido_ref.C!=null);
 if(con_ref.length){const ok=con_ref.filter(p=>p.C<=p.ruido_ref.C).length;
  if(con_ref.length===1)add('La única pareja del '+G+(ok?' no supera':' supera')+' el ruido máximo que mide el propio método a una profundidad comparable.');
  else add(sp(ok),' de ',sp(con_ref.length),' parejas del '+G+' no superan el ruido máximo que mide el propio método a una profundidad comparable.');}
 $('sub').textContent='Estudio '+D.meta.estudio+' · referencia '+D.meta.referencia+' · '+D.muestras.length+' muestras · '+D.pares.length+' parejas. Cada cifra viene de un fichero del estudio (ver abajo).';
}

function matriz(){
 const r=reglasOK.includes(st.regla)?st.regla:'C';
 seg($('seg-regla'),reglasOK.map(k=>[k,REGLAS[k].t]),r,k=>{st.regla=k;render();});
 $('desc-regla').textContent=REGLAS[r].d;
 const box=$('matrix-box'),ms=D.muestras,n=ms.length;
 const val=p=>p[r];
 const vs=D.pares.map(val).filter(v=>v!=null);const max=Math.max(1,...vs);
 const g=mk('div','matrix');g.style.gridTemplateColumns='minmax(3.2rem,auto) repeat('+(n-1)+',minmax(3.4rem,1fr))';
 const head=m=>{const d=mk('div','mh');d.append(mk('span',null,m.corta));if(m.etiqueta)d.append(mk('small',null,m.etiqueta));return d;};
 g.append(mk('div'));ms.slice(1).forEach(m=>g.append(head(m)));
 const find=(x,y)=>D.pares.find(p=>(p.a===x&&p.b===y)||(p.a===y&&p.b===x));
 ms.slice(0,-1).forEach((a,i)=>{g.append(head(a));ms.forEach((b,j)=>{if(j===0)return;const c=mk('div','cell');
  if(j<=i){c.classList.add('empty');g.append(c);return;}
  const p=find(a.id,b.id);
  if(p&&val(p)!=null){const v=val(p),pct=Math.round(10+70*Math.sqrt(v/max));c.textContent=v;c.style.background='color-mix(in srgb, '+COL[p.tipo]+' '+pct+'%, transparent)';
   c.addEventListener('mousemove',ev=>tip(box,ev,[a.corta+(a.etiqueta?' ('+a.etiqueta+')':'')+' frente a '+b.corta+(b.etiqueta?' ('+b.etiqueta+')':''),TIPOS[p.tipo],'A · cruda: '+p.A,'B · con máscara: '+p.B,'C · sin ambiguos: '+p.C].concat(D.meta.hay_d?['D · consenso: '+p.D]:[])));
   c.addEventListener('mouseleave',()=>untip(box));}
  g.append(c);});});
 box.replaceChildren(g);
}

function ruido(){
 const r=['A','B','C'].includes(st.ruido)?st.ruido:'C';
 seg($('seg-ruido'),['A','B','C'].map(k=>[k,REGLAS[k].t]),r,k=>{st.ruido=k;render();});
 $('chk-resto').checked=st.resto;$('lbl-resto').lastChild.textContent=' Incluir las parejas con el resto de muestras';
 $('ruido-nota').textContent='Los círculos son pruebas con una sola muestra partida en dos mitades: son el mismo genoma, así que toda diferencia entre ellas es un falso SNP. Los rombos son las parejas del estudio, colocadas según la profundidad de su muestra más débil.';
 const box=$('noise-box');
 if(!D.ruido.length){box.replaceChildren(mk('p','note','Sin pruebas de mitades: ejecuta anexos/prueba_mitades.py y vuelve a generar este resumen.'));$('leg').replaceChildren();return;}
 const noise=D.ruido.map(t=>({x:t.prof,y:t[r],lab:t.prueba,rep:t.rep}));
 const obs=D.pares.filter(p=>p.prof_min&&(p.tipo==='dentro'||st.resto)).map(p=>({x:p.prof_min,y:p[r],lab:p.par,t:p.tipo,ref:p.ruido_ref?p.ruido_ref[r]:null}));
 const spread=(pts,s)=>{const m=new Map();pts.forEach(p=>{const k=p.x+'|'+p.y;if(!m.has(k))m.set(k,[]);m.get(k).push(p);});m.forEach(g=>g.forEach((p,i)=>{p.px=p.x+(i-(g.length-1)/2)*s;}));};
 spread(noise,1.1);spread(obs,1.1);
 const item=(cls,col,t)=>{const s=mk('span');const i=mk('i','sw '+cls);i.style.background=col;s.append(i,document.createTextNode(t));return s;};
 $('leg').replaceChildren(item('r','var(--c1)','Mitades de una misma muestra (todo es falso)'),item('d','var(--c2)','Parejas dentro del '+G),...(st.resto?[item('d','var(--c3)','Parejas '+G+' frente al resto')]:[]));
 const W=Math.max(box.clientWidth,260),H=320,m={t:24,r:16,b:44,l:40};
 const all=noise.concat(obs),xs=all.map(d=>d.x);
 const x0=Math.max(0,Math.floor((Math.min(...xs)-5)/10)*10),x1=Math.ceil((Math.max(...xs)+5)/10)*10;
 const ymax=Math.max(1,...all.map(d=>d.y))*1.12;
 const nice=(v)=>{const e=Math.pow(10,Math.floor(Math.log10(v))),f=v/e;return (f<=1?1:f<=2?2:f<=5?5:10)*e;};
 const step=nice(ymax/5),top=Math.ceil(ymax/step)*step,yt=[];for(let v=0;v<=top+1e-9;v+=step)yt.push(v);
 const fmt=v=>String(Math.round(v*100)/100);
 const svg=document.createElementNS(NS,'svg');svg.setAttribute('width','100%');svg.setAttribute('viewBox','0 0 '+W+' '+H);svg.setAttribute('role','img');
 const meas=document.createElementNS(NS,'text');meas.setAttribute('class','tick');svg.append(meas);box.replaceChildren(svg);
 m.l=Math.ceil(Math.max(...yt.map(t=>{meas.textContent=fmt(t);return meas.getComputedTextLength();})))+16;svg.removeChild(meas);
 const X=v=>m.l+(v-x0)/(x1-x0)*(W-m.l-m.r),Y=v=>H-m.b-v/top*(H-m.b-m.t);
 const T=(txt,x,y,cls,anc)=>{const t=document.createElementNS(NS,'text');t.setAttribute('class',cls);t.setAttribute('x',x);t.setAttribute('y',y);if(anc)t.setAttribute('text-anchor',anc);t.textContent=txt;svg.append(t);return t;};
 yt.forEach(t=>{const l=document.createElementNS(NS,'line');l.setAttribute('class','grid');l.setAttribute('x1',m.l);l.setAttribute('x2',W-m.r);l.setAttribute('y1',Y(t));l.setAttribute('y2',Y(t));svg.append(l);const tx=T(fmt(t),m.l-8,Y(t),'tick','end');tx.setAttribute('dy','0.32em');});
 const nt=Math.max(3,Math.floor(W/80)),sx=nice((x1-x0)/nt);for(let v=Math.ceil(x0/sx)*sx;v<=x1+1e-9;v+=sx)T(fmt(v)+'×',X(v),H-m.b+16,'tick','middle');
 T('Profundidad (veces el genoma)',(m.l+W-m.r)/2,H-6,'axt','middle');T('Diferencias · '+REGLAS[r].t,4,12,'axt');
 noise.forEach(d=>{const c=document.createElementNS(NS,'circle');c.setAttribute('cx',X(d.px));c.setAttribute('cy',Y(d.y));c.setAttribute('r',6);c.style.fill='var(--c1)';c.setAttribute('fill-opacity','.85');c.style.stroke='var(--panel)';c.setAttribute('stroke-width','1.5');
  c.addEventListener('mousemove',ev=>tip(box,ev,[d.lab,'Réplica '+d.rep,'Falsos SNP: '+d.y]));c.addEventListener('mouseleave',()=>untip(box));svg.append(c);});
 obs.forEach(d=>{const p=document.createElementNS(NS,'path');const s=9;p.setAttribute('d','M0,'+(-s)+'L'+s+',0L0,'+s+'L'+(-s)+',0Z');p.setAttribute('transform','translate('+X(d.px)+','+Y(d.y)+')');p.style.fill=COL[d.t];p.setAttribute('fill-opacity','.9');p.style.stroke='var(--panel)';p.setAttribute('stroke-width','1.5');
  const l=['Pareja '+d.lab,'Diferencias: '+d.y,'Profundidad de la muestra más débil: '+d.x+'×'];
  if(d.ref!=null)l.push('Ruido máximo medido a profundidad comparable: '+d.ref+(d.y>d.ref?' (la pareja lo supera)':''));
  p.addEventListener('mousemove',ev=>tip(box,ev,l));p.addEventListener('mouseleave',()=>untip(box));svg.append(p);});
}
$('chk-resto').addEventListener('change',e=>{st.resto=e.target.checked;render();});

function corte(){
 const C=D.cortes;const sec=$('corte');
 if(!C.valores.length){sec.hidden=true;return;}
 seg($('seg-corte'),C.valores.map(v=>[v,'Corte '+v.replace('.',',')]),st.corte,v=>{st.corte=v;render();});
 const vs=Object.values(C.variantes[st.corte]).sort((a,b)=>a-b),med=vs[Math.floor(vs.length/2)];
 const k=$('kpi-corte');k.replaceChildren(document.createTextNode('Variantes que llama cada muestra frente a la referencia (mediana): '),mk('span','big',med));
 const max=Math.max(1,...Object.values(C.pares).flat().map(r=>r.B));
 const mkb=(key,val,col)=>{const r=mk('div','br');const t=mk('div','bt'),b=mk('div','bar');b.style.width=Math.max(.8,val/max*100)+'%';b.style.background=col;t.append(b);r.append(mk('span',null,key),t,mk('span','bv',val));return r;};
 $('corte-box').replaceChildren(...C.pares[st.corte].map(r=>{const g=mk('div','bg');const l=mk('div','bl',r.par);l.append(mk('small',null,TIPOS[r.tipo]));g.append(l,mkb('B',r.B,'var(--muted)'),mkb('C',r.C,COL[r.tipo]));return g;}));
}

function coinc(){
 const sec=$('coinc'),C=D.coincidencias;
 if(!C.disponible){$('coinc-box').replaceChildren(mk('p','note','Sin datos: ejecuta anexos/diferencias_vs_falsos.py y vuelve a generar este resumen.'));$('sin-box').replaceChildren();return;}
 const t=mk('table');const th=mk('thead'),tr=mk('tr');['Pareja','Grupo','Diferencias C','Coinciden','Sin explicar'].forEach(h=>tr.append(mk('th',null,h)));th.append(tr);t.append(th);
 const tb=mk('tbody');C.pares.forEach(r=>{const x=mk('tr');[r.par,TIPOS[r.tipo],r.C,r.coinciden,r.sin_explicar].forEach(v=>x.append(mk('td',null,v)));tb.append(x);});t.append(tb);$('coinc-box').replaceChildren(t);
 const box=$('sin-box');box.replaceChildren();
 if(C.posiciones.length){
  box.append(mk('h3',null,'Posiciones del '+G+' que no coinciden'));
  box.append(mk('p','note','Son pocas posiciones repetidas en varias parejas, no diferencias independientes. Que no coincidan no demuestra que sean reales: la lista de falsos SNP sale de pocas pruebas y no es exhaustiva.'));
  const w=mk('div','sx'),t2=mk('table'),h2=mk('thead'),r2=mk('tr');['Posición','Alelo','Parejas','Lo llevan (lecturas del alelo / total)','No lo llevan','Avisos'].forEach(h=>r2.append(mk('th',null,h)));h2.append(r2);t2.append(h2);
  const b2=mk('tbody');C.posiciones.forEach(p=>{const x=mk('tr');[p.pos,p.alt,p.parejas.join(', '),p.portan.map(q=>q.m+': '+(q.alt!=null?q.alt:'?')+'/'+(q.dp!=null?q.dp:'?')).join(' · ')||'—',p.no_portan.join(', ')||'—',p.avisos.join('; ')||'—'].forEach(v=>x.append(mk('td',null,v)));b2.append(x);});
  t2.append(b2);w.append(t2);box.append(w);}
 else box.append(mk('p','note','No queda ninguna posición del '+G+' sin explicar.'));
}

function limites(){
 const nr=D.ruido.length,ng=D.muestras.filter(m=>m.grupo).length,nf=D.muestras.length-ng;
 const L=['Es un solo estudio: '+ng+' muestras en el '+G+' y '+nf+' fuera. "Indistinguibles con estos datos" no es "idénticos".',
 nr?'El ruido se midió partiendo una misma secuenciación en dos mitades ('+nr+' pruebas). No recoge las diferencias entre secuenciaciones distintas (otra tanda, otro basecaller), que pueden ser mayores.':'No hay pruebas de mitades: el ruido del método no está medido.',
 'No está medida la sensibilidad: una diferencia real con una fracción de lecturas por debajo del corte no se llama.',
 'El suelo para los sitios ambiguos ('+String(D.meta.suelo).replace('.',',')+') es una elección propia, no calibrada de forma independiente'+(D.meta.hay_d?'. La regla D usa GATK, cuyo ruido propio no se midió.':'.'),
 'No se midió la metilación: los motivos se excluyen por precaución, estén o no metilados.',
 'El tipo de secuencia, las resistencias y los plásmidos del informe no se han validado en este análisis.'];
 $('lim').replaceChildren(...L.map(t=>mk('li',null,t)));
}

function fuentes(){
 $('gen').textContent='Generado el '+D.meta.generado+' a partir de los ficheros del estudio. Genoma de referencia: '+D.meta.genoma_pb+' pb; profundidad = bases tras filtrar entre esa longitud.';
 const box=$('fuentes-box');box.replaceChildren(...D.fuentes.map(f=>{const d=mk('details');d.append(mk('summary',null,f.seccion+' ('+f.archivos.length+' ficheros)'));const u=mk('ul');f.archivos.forEach(a=>{const li=mk('li');li.append(mk('code',null,a));u.append(li);});d.append(u);return d;}));
}

function render(){cabecera();matriz();ruido();corte();coinc();limites();fuentes();}
let rt;window.addEventListener('resize',()=>{clearTimeout(rt);rt=setTimeout(ruido,120);});
render();
})();
</script></body></html>
"""

if __name__ == "__main__":
    main()
