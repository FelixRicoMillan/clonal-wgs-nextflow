#!/usr/bin/env python3
"""Dynamic HTML renderer for the WGS-ONT bacterial clonality pipeline.

Usage:
  python3 render_report.py pipeline_summary.json report.html

The renderer is deliberately species-agnostic: sections are populated from the
keys/results present in pipeline_summary.json and optional pair-level TSV files.
Missing/not-applicable modules are omitted or reported explicitly.
"""
import argparse, csv, glob, html, json, re, shutil
from datetime import datetime
from pathlib import Path

ap=argparse.ArgumentParser()
ap.add_argument('summary_json')
ap.add_argument('output_html')
ap.add_argument('--mode', choices=['phase1','phase2','final'], default='final', help='Tipo de informe: phase1, phase2 o final')
ap.add_argument('--format', choices=['html','pdf'], default='html', help='Formato de salida; HTML por defecto')
a=ap.parse_args()
summary_path=Path(a.summary_json).resolve()
root=summary_path.parent
d=json.loads(summary_path.read_text(encoding='utf-8'))

# ---------------------------------------------------------------------------
# Umbrales de visualización (solo presentación: no cambian qué detectan las
# herramientas). Se leen de config/analysis.yaml -> report_thresholds; si el
# archivo, PyYAML o la sección faltan, se usan estos valores de respaldo.
# Los hits que no cumplen el criterio NO se descartan: se pliegan en el HTML.
# ---------------------------------------------------------------------------
DEFAULT_THRESHOLDS = {
    'virulence_vfdb': {'visible': {'min_identity': 90, 'min_coverage': 90}},
    'amr': {'visible': {'min_identity': 90, 'min_coverage': 90}, 'flag_frameshift': True},
    'plasmids': {'visible': {'min_identity': 95, 'min_coverage': 90},
                 'possible': {'min_identity': 80, 'min_coverage': 60}},
}

def load_thresholds():
    cfg = json.loads(json.dumps(DEFAULT_THRESHOLDS))
    path = Path(__file__).resolve().parent.parent / 'config' / 'analysis.yaml'
    if not path.is_file():
        return cfg
    try:
        import yaml
        user = (yaml.safe_load(path.read_text(encoding='utf-8')) or {}).get('report_thresholds') or {}
    except Exception:
        return cfg
    if isinstance(user, dict):
        for section, values in user.items():
            if section in cfg and isinstance(values, dict):
                for key, val_ in values.items():
                    if isinstance(val_, dict) and isinstance(cfg[section].get(key), dict):
                        cfg[section][key].update(val_)
                    else:
                        cfg[section][key] = val_
    return cfg

THR = load_thresholds()

# Nombre visible del estudio, cuando figure expresamente en study.yaml.
# En validaciones sin nombre clínico, usar el identificador del directorio.
def study_name():
    study_dir = summary_path.parent.parent
    yaml_path = study_dir / 'study.yaml'
    if yaml_path.is_file():
        try:
            import yaml
            metadata = yaml.safe_load(yaml_path.read_text(encoding='utf-8')) or {}
            if isinstance(metadata, dict):
                for source in (metadata, metadata.get('study'), metadata.get('metadata')):
                    if not isinstance(source, dict):
                        continue
                    for key in ('outbreak_name', 'study_name', 'nombre_brote', 'nombre_estudio', 'name', 'title'):
                        candidate = source.get(key)
                        if isinstance(candidate, str) and candidate.strip():
                            return candidate.strip()
        except (ImportError, OSError, ValueError, TypeError):
            pass
    return study_dir.name

def report_stem():
    label = study_name()
    stem = re.sub(r'[^\w.-]+', '_', label, flags=re.UNICODE).strip('._')
    return stem[:120] or 'estudio_sin_nombre'

def E(x): return html.escape('' if x is None else str(x))
def val(x, default='No disponible'):
    s='' if x is None else str(x).strip()
    return s if s else default

def read_tsv(path):
    try:
        with open(path, newline='', encoding='utf-8', errors='replace') as f:
            return list(csv.DictReader(f, delimiter='\t'))
    except Exception:
        return []

def status_badge(s):
    s=val(s,'—'); sl=s.lower()
    cls='ok' if sl in {'ok','pass','passed'} else ('na' if sl in {'not_applicable','not available','not_available','—'} else 'warn')
    return f'<span class="badge {cls}">{E(s.replace("_"," "))}</span>'

def table(rows, columns, labels=None, compact=True):
    if not rows: return '<p class="muted">No disponible.</p>'
    labels=labels or {}
    cols=[c for c in columns if any(c in r for r in rows)]
    if not cols: return '<p class="muted">No disponible.</p>'
    out=['<div class="tablewrap"><table>','<thead><tr>']
    out += [f'<th>{E(labels.get(c,c))}</th>' for c in cols]
    out.append('</tr></thead><tbody>')
    for r in rows:
        out.append('<tr>')
        for c in cols:
            x=val(r.get(c),'—')
            out.append(f'<td>{E(x)}</td>')
        out.append('</tr>')
    out.append('</tbody></table></div>')
    return ''.join(out)

def pipe_records(raw):
    """Parse TSV records flattened by pipeline_summary as ' | ' separated lines."""
    raw=val(raw,'')
    parts=[p.strip() for p in raw.split(' | ') if p.strip()]
    if not parts: return [],[]
    header=None; rows=[]
    for p in parts:
        if p.startswith(('Running:','Software ','Database ','Using ','Processing:','Found ','Tip:','Done.','This is ','Checking ','Setting ','If you ','Making report','amrfinder took','ERRPR:')):
            continue
        fields=p.split('\t')
        if header is None and len(fields)>2:
            header=fields; continue
        if header and len(fields)>=2:
            fields += ['']*(len(header)-len(fields))
            rows.append(dict(zip(header,fields[:len(header)])))
    return header or [], rows

def _flattened_tsv(raw, required_columns):
    """Return header and first data row from a flattened TSV block.

    pipeline_summary stores original lines joined with `` | ``.  Locate the
    actual header by column names instead of assuming that the first tabbed
    record is data.
    """
    parts=[p.strip() for p in val(raw, '').split(' | ') if p.strip()]
    required={c.lower() for c in required_columns}
    for i, part in enumerate(parts):
        header=[x.strip() for x in part.split('\t')]
        if not required.issubset({x.lower() for x in header}):
            continue
        for candidate in parts[i+1:]:
            fields=[x.strip() for x in candidate.split('\t')]
            if len(fields) < len(header):
                continue
            row=dict(zip(header, fields[:len(header)]))
            return header, row
        break
    return [], None

def parse_mlst(raw):
    _, row=_flattened_tsv(raw, {'FILE','SCHEME','ST','STATUS','SCORE','ALLELES'})
    if not row:
        return None
    st=val(row.get('ST'),'—')
    if st in {'-', 'NA', 'N/A', 'None'}:
        st='—'
    return {
        'scheme':val(row.get('SCHEME'),'—'),
        'st':st,
        'status':val(row.get('STATUS'),'—'),
        'score':val(row.get('SCORE'),'—'),
        'alleles':val(row.get('ALLELES'),'—')
    }

def parse_kleborate(raw):
    _, row=_flattened_tsv(raw, {'strain','species','N50','ST'})
    if not row:
        return None
    st=val(row.get('ST'),'—')
    if st in {'-', 'NA', 'N/A', 'None'}:
        st='—'
    return {'species':val(row.get('species'),'—'), 'st':st}

def parse_ectyper(raw):
    text=val(raw,'')
    # Prefer the final tabular INFO record when present.
    m=re.search(r'assembly\t([^\t|]+)\t[^\t|]*\t[^\t|]*\t[^\t|]*\t([^\t|]+)\t([^\t|]+)\t([^\t|]+)', text)
    if m: return {'species':m.group(1),'O':m.group(2),'H':m.group(3),'serotype':m.group(4)}
    o=re.search(r"'serogroup':\s*'(O[^']+)'",text); h=re.search(r"'serogroup':\s*'(H[^']+)'",text)
    if o or h:
        O=o.group(1) if o else '—'; H=h.group(1) if h else '—'
        return {'species':'—','O':O,'H':H,'serotype':f'{O}:{H}' if O!='—' and H!='—' else '—'}
    return None

def gene_rows(raw, kind):
    _,rows=pipe_records(raw)
    out=[]
    for r in rows:
        gene=r.get('GENE') or r.get('Element symbol') or r.get('Gene symbol') or r.get('Element name') or '—'
        ident=r.get('%IDENTITY') or r.get('% Identity to reference') or '—'
        cov=r.get('%COVERAGE') or r.get('% Coverage of reference') or '—'
        prod=r.get('PRODUCT') or r.get('Element name') or r.get('Class') or '—'
        out.append({'gene':gene,'identity':ident,'coverage':cov,'product':prod,
                    'method':r.get('Method') or '', 'subtype':r.get('Subtype') or ''})
    return out

def unique_genes(rows):
    seen=set(); out=[]
    for r in rows:
        key=(r['gene'],r['product'])
        if key not in seen:
            seen.add(key); out.append(r)
    return out

def card(title,value,sub=''):
    sub_html = f'<div class="card-sub">{E(sub)}</div>' if sub else ''
    return f'<div class="card"><div class="card-title">{E(title)}</div><div class="card-value">{E(value)}</div>{sub_html}</div>'

qc=d.get('qc') or []
chars=d.get('characterization') or []
pairs=d.get('pairwise') or []
meth=d.get('methylation') or []
samples=[r.get('sample') for r in qc if r.get('sample')] or [r.get('sample') for r in chars if r.get('sample')]
species=sorted({val(r.get('kraken_species') or r.get('expected_species'),'') for r in chars if val(r.get('kraken_species') or r.get('expected_species'),'')})
refs=sorted({val(r.get('reference'),'') for r in pairs if val(r.get('reference'),'')})

# Discover Phase-2 pair outputs from the actual study layout.
# summary_path = <study>/results/pipeline_summary.json
study_root = root.parent
pair_dirs = (sorted((study_root / "comparisons" / "core_snp").glob("ref_*/pairs"))
             + sorted((study_root / "outputs" / "phase2" / "core_snp").glob("ref_*/pairs")))
four = []
artifacts = []
gatk_distances = []
gatk_concordance = []
for pair_dir in pair_dirs:
    for f in sorted(pair_dir.glob("*.gatk_snp_distance.tsv")):
        gatk_distances.extend(read_tsv(f))
    for f in sorted(pair_dir.glob("*.gatk_bcftools_concordance.tsv")):
        comp = f.name.removesuffix(".gatk_bcftools_concordance.tsv").replace("_vs_", " vs ")
        gatk_concordance.extend({"comparison": comp, **r} for r in read_tsv(f))
    for f in sorted(pair_dir.glob("*.four_branch_comparison.tsv")):
        four.extend(read_tsv(f))
    for f in sorted(pair_dir.glob("*.snp_artifacts.summary.tsv")):
        comparison = f.name.removesuffix(".snp_artifacts.summary.tsv").replace("_vs_", " vs ")
        for artifact_row in read_tsv(f):
            artifacts.append({"comparison": comparison, **artifact_row})

if not four:
    four = d.get('four_branch') or []

# Tabla comparada A/B/C/D y parámetros de la fase 2: del resumen JSON o, si faltan, de los archivos.
dist_cmp = list(d.get('distancias_comparadas') or [])
if not dist_cmp:
    for pair_dir in pair_dirs:
        f = pair_dir.parent / 'distancias_comparadas.tsv'
        if f.is_file():
            dist_cmp.extend(read_tsv(f))
phase2_params = list(d.get('phase2_parameters') or [])
if not phase2_params:
    for base in (study_root / "outputs" / "phase2" / "core_snp", study_root / "comparisons" / "core_snp"):
        f = base / 'phase2_parameters.tsv'
        if f.is_file():
            phase2_params = read_tsv(f)
            break

# Summary cards
cards=[card('Aislados',len(samples)),card('Especie(s)',', '.join(species) if species else 'No disponible')]
if refs: cards.append(card('Referencia',', '.join(refs)))
if pairs:
    cards.append(card('Comparaciones SNP',len(pairs)))
    if len(pairs)==1:
        cards.append(card('Distancia SNP',val(pairs[0].get('snp_distance')),'BCFtools / rama principal'))
        cards.append(card('Genoma comparable',f"{int(float(pairs[0].get('callable_shared_bp',0))):,} bp".replace(',','.'),'callable compartido'))

# Taxonomy
TAX_LABEL={'sample':'Muestra','expected_species':'Especie esperada / MALDI','kraken_species':'Kraken2','kraken_pct':'Kraken2 (%)','bracken_species':'Bracken','bracken_pct':'Bracken (%)'}
tax_html=table(chars,list(TAX_LABEL),TAX_LABEL)

# Characterization concise table
char_rows=[]
for r in chars:
    typing = r.get('typing_normalized') or {}
    ml = typing.get('mlst') if isinstance(typing, dict) else None
    specific = typing.get('specific_typing') if isinstance(typing, dict) else None
    isolate_species = val(r.get('kraken_species') or r.get('expected_species'), '—')
    st = val(ml.get('st'), '—') if isinstance(ml, dict) else '—'
    # Prefer verified read-based Krocus ST; never display execution status as ST.
    if st in {'—', '-', 'NA', 'N/A', 'None'}:
        krocus_st = val(r.get('krocus_final_st'), '—')
        if re.fullmatch(r'\d+', krocus_st) and val(r.get('krocus_status'), '') == 'OK':
            st = krocus_st
    mlst_result = (f"{isolate_species} / ST{st.removeprefix('ST').strip()}"
                   if re.fullmatch(r'(?:ST)?\d+', st) else 'No determinado')
    typing_tool = 'Tipado específico'
    typing_result = '—'
    if isinstance(specific, dict) and specific.get('result'):
        typing_tool = f"{specific.get('tool', 'Tipado específico')} / Tipado específico"
        typing_result = f"{isolate_species} / {specific['result']}"
    spa_type = val(r.get('spa_type') or r.get('spa_result'), '—')
    if not re.fullmatch(r't\d+', spa_type):
        spa_type = '—'
    char_rows.append({'sample':r.get('sample','—'),
                      'mlst':mlst_result, 'spa':spa_type, 'typing_tool':typing_tool,
                      'typing_result':typing_result})

# The specific-typing tool is normally species-specific within one report.  Put
# its name in the column heading when all rows use the same tool.
typing_tools={r['typing_tool'] for r in char_rows if r.get('typing_tool') and r['typing_tool'] != 'Tipado específico'}
typing_label=(next(iter(typing_tools)) if len(typing_tools)==1 else 'Tipado específico')
char_columns=['sample','mlst']
if any(r.get('spa') != '—' for r in char_rows):
    char_columns.append('spa')
if any(r.get('typing_result') != '—' for r in char_rows):
    char_columns.append('typing_result')
char_html=table(char_rows,char_columns,
                {'sample':'Muestra','mlst':'MLST / ST',
                 'spa':'spa (S. aureus)', 'typing_result':typing_label})

# AMR, virulence, plasmids per sample
# Criterio de visibilidad (configurable en config/analysis.yaml). Los hits que no
# lo cumplen se pliegan en un <details>, nunca se eliminan del HTML.

def _num(x):
    try:
        return float(str(x).strip().rstrip('%'))
    except (TypeError, ValueError):
        return None

def vfdb_confidence(identity, coverage):
    """Confianza orientativa de un hit de VFDB (no filtra: solo clasifica)."""
    i=_num(identity); c=_num(coverage)
    if i is None or c is None:
        return ('—', 9)
    if i < 90: return ('Homólogo', 3)
    if i >= 95 and c >= 90: return ('Alta', 0)
    if c >= 60: return ('Probable', 1)
    return ('Parcial', 2)

def rank_vfdb(rows):
    for r in rows:
        r['confidence'], r['_rank'] = vfdb_confidence(r['identity'], r['coverage'])
    def ident(r):
        return _num(r['identity']) or 0.0
    return sorted(rows, key=lambda r: (r['_rank'], -ident(r)))

_DISRUPTIVE_RE = re.compile(r'\d+[A-Za-z*]*fs(?:Ter\d*)?|fsTer|_[A-Z]\d+\*')

def is_disruptive(row):
    """Mutación disruptiva (frameshift/truncamiento) según AMRFinderPlus."""
    if 'DISRUPT' in str(row.get('subtype','')).upper():
        return True
    return bool(_DISRUPTIVE_RE.search(str(row.get('gene',''))))

def classify_hit(row, kind):
    """(nivel, motivo). nivel: 'visible' | 'folded' | 'below' (solo plásmidos)."""
    i=_num(row.get('identity')); c=_num(row.get('coverage'))
    if i is None or c is None:
        return ('visible', '')      # sin datos numéricos: no se oculta nada que no se pueda evaluar
    if kind=='vfdb':
        t=THR['virulence_vfdb']['visible']
        if i>=t['min_identity'] and c>=t['min_coverage']:
            return ('visible','')
        return ('folded', f"identidad {i:g} % / cobertura {c:g} % ({row.get('confidence','—')})")
    if kind=='amr':
        t=THR['amr']['visible']
        if THR['amr'].get('flag_frameshift', True) and is_disruptive(row):
            return ('folded','mutación disruptiva (frameshift/truncamiento): confirmar con lecturas; posible efecto del ensamblado sin pulir')
        if i>=t['min_identity'] and c>=t['min_coverage']:
            return ('visible','')
        return ('folded', f'identidad {i:g} % / cobertura {c:g} % por debajo del criterio')
    if kind=='plasmid':
        t=THR['plasmids']['visible']; p=THR['plasmids']['possible']
        if i>=t['min_identity'] and c>=t['min_coverage']:
            return ('visible','')
        if i>=p['min_identity'] and c>=p['min_coverage']:
            return ('folded', f'réplicon posible: identidad {i:g} % / cobertura {c:g} %')
        return ('below', f'identidad {i:g} % / cobertura {c:g} %')
    return ('visible','')

def _criterion_note(kind):
    if kind=='vfdb':
        t=THR['virulence_vfdb']['visible']
        return (f'Visibles: identidad ≥{t["min_identity"]:g} % y cobertura ≥{t["min_coverage"]:g} %. '
                'El resto (cobertura baja, parciales u homólogos de otras especies) está plegado. '
                'Confianza orientativa: <strong>Alta</strong> = identidad ≥95 % y cobertura ≥90 %; '
                '<strong>Probable</strong> = identidad ≥90 % y cobertura ≥60 %; <strong>Parcial</strong> = identidad ≥90 % con cobertura '
                '&lt;60 % (puede deberse a un ensamblaje fragmentado en ONT); <strong>Homólogo</strong> = identidad &lt;90 %. '
                'La presencia de un gen no implica expresión ni patotipo.')
    if kind=='amr':
        t=THR['amr']['visible']
        extra=(' Las mutaciones disruptivas (frameshift/truncamiento, subtipo POINT_DISRUPT) se pliegan aparte: '
               'con ensamblados ONT sin pulir pueden ser error de ensamblado y deben confirmarse con las lecturas.'
               if THR['amr'].get('flag_frameshift', True) else '')
        return (f'Visibles: identidad ≥{t["min_identity"]:g} % y cobertura ≥{t["min_coverage"]:g} %.{extra}')
    if kind=='plasmid':
        t=THR['plasmids']['visible']; p=THR['plasmids']['possible']
        return (f'Visibles: identidad ≥{t["min_identity"]:g} % y cobertura ≥{t["min_coverage"]:g} %. '
                f'Plegados como «réplicon posible»: identidad ≥{p["min_identity"]:g} % y cobertura ≥{p["min_coverage"]:g} %. '
                'Por debajo de eso solo constan en la salida técnica.')
    return ''

def module_blocks(status_key,result_key,title,kind,limit=30):
    blocks=[]; any_module=False
    base_cols=['gene','identity','coverage','product']
    labels={'gene':'Gen / elemento','identity':'Identidad (%)','coverage':'Cobertura (%)','product':'Producto / descripción','confidence':'Confianza','reason':'Motivo'}
    for r in chars:
        if status_key not in r: continue
        any_module=True; st=val(r.get(status_key),'—'); rows=unique_genes(gene_rows(r.get(result_key,''),kind))
        if kind=='vfdb': rows=rank_vfdb(rows)
        head=f'<div class="module-head"><h3>{E(r.get("sample","Muestra"))}</h3>{status_badge(st) if st != "OK" else ""}</div>'
        if st=='NOT_APPLICABLE': content='<p class="muted">No aplicable a este aislado/especie.</p>'
        elif st!='OK': content='<p class="muted">El módulo no produjo un resultado utilizable.</p>'
        elif not rows: content='<p><strong>Sin detecciones reportables</strong> en la salida resumida.</p>'
        else:
            visible=[]; folded=[]; below=[]
            for x in rows:
                level, reason = classify_hit(x, kind)
                x['reason']=reason
                (visible if level=='visible' else folded if level=='folded' else below).append(x)
            cols=base_cols+(['confidence'] if kind=='vfdb' else [])
            if visible:
                shown=visible[:limit]
                content=table(shown,cols,labels)
                if len(visible)>limit:
                    content+=f'<p class="muted">Se muestran {limit} de {len(visible)} detecciones visibles; el detalle completo permanece en la salida técnica.</p>'
            else:
                content='<p><strong>Sin detecciones que cumplan el criterio de visibilidad.</strong></p>'
            if kind=='vfdb':
                counts={}
                for x in rows: counts[x['confidence']]=counts.get(x['confidence'],0)+1
                resumen=' · '.join(f'{k}: {counts[k]}' for k in ('Alta','Probable','Parcial','Homólogo','—') if k in counts)
                content+=f'<p class="muted">Confianza de las detecciones (todas) — {E(resumen)}. Ordenadas de mayor a menor confianza.</p>'
            if folded:
                content+=(f'<p class="muted">{len(folded)} detección(es) plegada(s) por no cumplir el criterio '
                          '(visibles en el informe HTML, desplegando el bloque).</p>')
                content+=(f'<details><summary>Detecciones de menor confianza o a revisar ({len(folded)})</summary>'
                          +table(folded,cols+['reason'],labels)+'</details>')
            if below:
                content+=f'<p class="muted">{len(below)} detección(es) por debajo del mínimo de «posible»; constan solo en la salida técnica.</p>'
        blocks.append('<div class="module">'+head+content+'</div>')
    return ''.join(blocks) if any_module else '<p class="muted">Módulo no disponible en este análisis.</p>'

def _with_note(html_block, kind):
    if 'class="module"' not in html_block: return html_block
    return html_block+'<p class="muted">'+_criterion_note(kind)+'</p>'

amr_html=_with_note(module_blocks('amrfinderplus_status','amrfinderplus_result','AMR','amr'),'amr')
vir_html=_with_note(module_blocks('abricate_vfdb_status','abricate_vfdb_result','VFDB','vfdb'),'vfdb')
plas_html=_with_note(module_blocks('abricate_plasmidfinder_status','abricate_plasmidfinder_result','PlasmidFinder','plasmid'),'plasmid')

# SNP table
SNP_LABEL={'sample_a':'Aislado A','sample_b':'Aislado B','species':'Especie','reference':'Referencia','callable_shared_bp':'Callable compartido (bp)','snp_distance':'Distancia SNP','snp_per_mbp':'SNP/Mb','min_dp':'DP mín.','min_af':'AF mín.'}
snp_html=table(pairs,list(SNP_LABEL),SNP_LABEL)

# Distancias comparadas A/B/C/D y parámetros usados (solo presentación de resultados ya calculados).
_pp={r.get('parameter'):r.get('value','') for r in phase2_params}
cmp_html=''
if _pp.get('mask_methylation_motifs')=='true':
    cmp_html+='<p class="muted">La distancia principal de la tabla anterior (BCFtools) excluye, además de homopolímeros, repeticiones y profagos, los sitios con motivos de metilación de la especie.</p>'
elif _pp.get('mask_methylation_motifs')=='false':
    cmp_html+='<p class="muted">La distancia principal de la tabla anterior (BCFtools) NO excluye los motivos de metilación (máscara desactivada).</p>'
if 'motivos=ninguno' in _pp.get('methylation_motif_mask',''):
    cmp_html+='<div class="notice">Esta especie no tiene motivos de metilación definidos en el pipeline: la distancia B es igual a la A.</div>'
if dist_cmp:
    CMP_LABEL={'par':'Pareja','A_bcftools_cruda':'A cruda (BCFtools)','B_bcftools_con_mascara':'B con máscara (BCFtools)',
               'C_bcftools_sin_ambiguos':'C sin ambiguos (BCFtools)','D_consenso_2_llamadores':'D consenso BCFtools+GATK',
               'A_gatk_cruda':'A cruda (GATK)','B_gatk_con_mascara':'B con máscara (GATK)','C_gatk_sin_ambiguos':'C sin ambiguos (GATK)',
               'sitios_quitados_por_mascara':'Sitios quitados por la máscara de motivos','sitios_ambiguos_ignorados':'Sitios ambiguos ignorados'}
    cmp_html+=('<h3>Distancias SNP comparadas (A / B / C / D)</h3>'
        '<div class="notice"><strong>A</strong> = distancia cruda (con máscaras de homopolímeros, repeticiones y profagos, sin motivos de metilación). '
        '<strong>B</strong> = A excluyendo además los sitios con motivos de metilación de la especie (E. coli: Dam GATC y Dcm CC[AT]GG). '
        '<strong>C</strong> = B ignorando las posiciones donde la otra muestra lleva la misma variante por debajo del umbral de AF (no se cuentan como referencia). '
        '<strong>D</strong> = consenso: C exigiendo que BCFtools y GATK coincidan (solo si GATK está activado). '
        'Las máscaras de motivos no demuestran metilación: excluyen todos los sitios con el motivo, estén metilados o no. '
        'C y D son análisis de sensibilidad y no sustituyen a la distancia principal.</div>'
        +table(dist_cmp,list(CMP_LABEL),CMP_LABEL))
# Los parámetros de la Fase 2 se muestran al final del informe (después de la trazabilidad).
params_html = table(phase2_params,['parameter','value'],{'parameter':'Parámetro','value':'Valor'}) if phase2_params else ''

# Four branches if available
if four:
    four_html=table(four,list(four[0].keys()),labels={})
else:
    four_html='<p class="muted">No se encontró <code>four_branch_comparison.tsv</code> junto al resumen. Si existe en el directorio completo del run, se incorporará automáticamente.</p>'

# GATK UnifiedGenotyper (rama de validación ONT, solo si se activó)
gatk_html=''
if gatk_distances:
    gatk_html+='<h3>GATK UnifiedGenotyper (validación ONT)</h3>'+table(gatk_distances,
        ['sample_a','sample_b','callable_shared_bp','snp_distance','snp_per_mbp'],
        {'sample_a':'Aislado A','sample_b':'Aislado B','callable_shared_bp':'Callable compartido (bp)',
         'snp_distance':'Distancia SNP (GATK)','snp_per_mbp':'SNP/Mb'})
if gatk_concordance:
    gatk_html+='<h3>Concordancia GATK / BCFtools</h3>'+table(gatk_concordance,
        ['comparison','bcftools_sites','gatk_sites','shared_sites','bcftools_only','gatk_only','jaccard'],
        {'comparison':'Comparación','bcftools_sites':'SNP BCFtools','gatk_sites':'SNP GATK','shared_sites':'Compartidos',
         'bcftools_only':'Solo BCFtools','gatk_only':'Solo GATK','jaccard':'Jaccard'})
    gatk_html+='<p class="muted">Jaccard: proporción de sitios SNP compartidos entre ambas ramas; NA cuando no hay SNP que comparar.</p>'

_branches=['BCFtools']
if gatk_html: _branches.append('GATK')
if any((r.get('caller') or '').strip().lower()=='clair3' for r in four): _branches.append('Clair3')
branches_label=' / '.join(_branches)

# Methylation
meth_html=table(meth,['sample','status','evidence','detail'],{'sample':'Muestra','status':'Estado','evidence':'Evidencia','detail':'Detalle'})
art_html=table(artifacts,list(artifacts[0].keys()), {'comparison':'Comparación', 'group':'Grupo'}) if artifacts else '<p class="muted">No se encontró resumen de artefactos en este directorio.</p>'

# NJ tree visualization from Newick.
# Parse the topology recursively: internal Newick labels (e.g. Inner1/Inner2)
# remain structural nodes and are never rendered as isolate leaves.
class _TreeNode:
    def __init__(self, name='', length=0.0, children=None):
        self.name=name
        self.length=length
        self.children=children or []
        self.x=0.0
        self.y=0.0

def _parse_newick(newick):
    s=val(newick,'').strip()
    if not s:
        return None
    i=0

    def skip_ws():
        nonlocal i
        while i < len(s) and s[i].isspace():
            i += 1

    def token():
        nonlocal i
        skip_ws()
        j=i
        while i < len(s) and s[i] not in ',():;':
            i += 1
        return s[j:i].strip()

    def branch_length():
        nonlocal i
        skip_ws()
        if i >= len(s) or s[i] != ':':
            return 0.0
        i += 1
        skip_ws()
        j=i
        while i < len(s) and s[i] not in ',();':
            i += 1
        raw=s[j:i].strip()
        try:
            return float(raw)
        except ValueError:
            return 0.0

    def subtree():
        nonlocal i
        skip_ws()
        if i < len(s) and s[i] == '(':
            i += 1
            children=[]
            while True:
                children.append(subtree())
                skip_ws()
                if i < len(s) and s[i] == ',':
                    i += 1
                    continue
                if i < len(s) and s[i] == ')':
                    i += 1
                    break
                raise ValueError('Newick inválido')
            name=token()  # internal label, retained structurally but not displayed
            length=branch_length()
            return _TreeNode(name=name, length=length, children=children)
        name=token()
        if not name:
            raise ValueError('Hoja Newick sin nombre')
        length=branch_length()
        return _TreeNode(name=name, length=length)

    root_node=subtree()
    skip_ws()
    if i < len(s) and s[i] == ';':
        i += 1
    skip_ws()
    if i != len(s):
        raise ValueError('Contenido Newick no reconocido')
    return root_node

def tree_svg(newick):
    s=val(newick,'')
    try:
        root_node=_parse_newick(s)
    except Exception:
        return '<p class="muted">Árbol no disponible: Newick no interpretable.</p><details><summary>Ver Newick</summary><pre>'+E(s)+'</pre></details>'
    if root_node is None:
        return '<p class="muted">Árbol no disponible.</p>'

    leaves=[]
    def collect(node):
        if node.children:
            for child in node.children:
                collect(child)
        else:
            leaves.append(node)
    collect(root_node)
    if not leaves:
        return '<p class="muted">Árbol no disponible.</p>'

    top=30; gap=52
    for idx, leaf in enumerate(leaves):
        leaf.y=top+idx*gap

    def set_y(node):
        if node.children:
            for child in node.children:
                set_y(child)
            node.y=sum(child.y for child in node.children)/len(node.children)
    set_y(root_node)

    max_dist=0.0
    def set_distance(node, dist=0.0):
        nonlocal max_dist
        node.x=dist
        max_dist=max(max_dist, dist)
        for child in node.children:
            set_distance(child, dist+max(0.0, child.length))
    set_distance(root_node)

    # If all branch lengths are zero/missing, use topological depth so the tree
    # remains informative instead of collapsing to a vertical line.
    if max_dist <= 0:
        max_depth=0
        def set_depth(node, depth=0):
            nonlocal max_depth
            node.x=float(depth)
            max_depth=max(max_depth, depth)
            for child in node.children:
                set_depth(child, depth+1)
        set_depth(root_node)
        max_dist=float(max_depth or 1)

    W=900; rootx=40; plot_width=560
    H=max(110, top*2+gap*(len(leaves)-1))
    scale=plot_width/max_dist if max_dist else 1.0
    parts=[f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Árbol filogenético SNP">']

    def draw(node):
        x=rootx+node.x*scale
        if node.children:
            child_ys=[child.y for child in node.children]
            parts.append(f'<line x1="{x:.2f}" y1="{min(child_ys):.2f}" x2="{x:.2f}" y2="{max(child_ys):.2f}" class="tree-line"/>')
            for child in node.children:
                cx=rootx+child.x*scale
                parts.append(f'<line x1="{x:.2f}" y1="{child.y:.2f}" x2="{cx:.2f}" y2="{child.y:.2f}" class="tree-line"/>')
                draw(child)
        else:
            parts.append(f'<circle cx="{x:.2f}" cy="{node.y:.2f}" r="5" class="tree-dot"/>')
            parts.append(f'<text x="{x+12:.2f}" y="{node.y+5:.2f}" class="tree-label">{E(node.name)}</text>')
    draw(root_node)

    parts.append('</svg>')
    return '<div class="tree">'+''.join(parts)+'</div><details><summary>Ver Newick</summary><pre>'+E(s)+'</pre></details>'

tree_html=tree_svg(d.get('tree'))

# Technical details: keep raw logs accessible, never let them break layout.
tech=[]
for r in chars:
    tech.append(f'<details><summary>{E(r.get("sample","Muestra"))}: salida técnica de caracterización</summary><div class="rawgrid">')
    for k,v in r.items():
        if k=='sample': continue
        tech.append(f'<div class="rawitem"><strong>{E(k)}</strong><pre>{E(val(v,"—"))}</pre></div>')
    tech.append('</div></details>')
tech_html=''.join(tech) or '<p class="muted">No disponible.</p>'

css=r'''
:root{--ink:#17324d;--blue:#075985;--line:#d8e4ec;--soft:#f6fafc;--ok:#087f5b;--warn:#b26a00}
*{box-sizing:border-box}html,body{max-width:100%;overflow-x:hidden}body{margin:0;background:#f3f7fa;color:var(--ink);font-family:Inter,Arial,sans-serif;line-height:1.42}
header{background:linear-gradient(120deg,#064e7a,#0877a8);color:white;padding:30px max(24px,calc((100vw - 1240px)/2));}header h1{margin:0 0 5px;font-size:30px}header p{margin:0;opacity:.9}
main{max-width:1240px;margin:24px auto 60px;padding:0 20px}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(175px,1fr));gap:12px;margin:18px 0 26px}.card,.section,.module{background:white;border:1px solid var(--line);border-radius:12px}.card{padding:15px}.card-title{font-size:12px;text-transform:uppercase;letter-spacing:.05em;color:#60778b}.card-value{font-size:22px;font-weight:700;color:#075985;margin-top:3px;overflow-wrap:anywhere}.card-sub{font-size:12px;color:#6c7f8f;margin-top:3px}
.section{padding:20px;margin:16px 0}.section h2{margin:0 0 14px;color:var(--blue);font-size:21px}.section h3{font-size:16px;margin:0}.section-note{margin:-5px 0 15px;color:#647789;font-size:13px}.tablewrap{width:100%;overflow-x:auto;border:1px solid var(--line);border-radius:8px}table{border-collapse:collapse;width:100%;min-width:650px}th,td{padding:8px 10px;border-bottom:1px solid var(--line);font-size:13px;text-align:left;vertical-align:top}th{background:#eaf5fb;color:#143e5b;white-space:nowrap}td{max-width:420px;overflow-wrap:break-word}tr:last-child td{border-bottom:0}.module{padding:14px;margin:10px 0;background:#fbfdfe}.module-head{display:flex;align-items:center;gap:10px;margin-bottom:10px}.badge{display:inline-block;padding:2px 8px;border-radius:999px;font-size:11px;font-weight:700;background:#fff1d6;color:var(--warn)}.badge.ok{background:#ddf7ec;color:var(--ok)}.badge.na{background:#eef2f5;color:#657684}.muted{color:#687c8d}.notice{background:#fff7e8;border-left:4px solid #e59b19;padding:10px 13px;border-radius:5px}.tree{overflow-x:auto}.tree svg{width:100%;min-width:700px;max-height:420px}.tree-line{stroke:#2777a7;stroke-width:2}.tree-dot{fill:#075985}.tree-label{font:14px Arial;fill:#17324d}details{margin:10px 0;border:1px solid var(--line);border-radius:8px;padding:10px;background:#fbfdfe}summary{cursor:pointer;font-weight:700;color:#075985}pre{white-space:pre-wrap;overflow-wrap:anywhere;word-break:break-word;font-size:11px;background:#f4f7f9;padding:10px;border-radius:6px;max-width:100%}.rawgrid{display:grid;gap:8px}.rawitem{min-width:0}code{overflow-wrap:anywhere}
@media(max-width:700px){header h1{font-size:24px}main{padding:0 10px}.section{padding:14px}.cards{grid-template-columns:1fr 1fr}}
@media print{body{background:white}header{background:white;color:#17324d;padding:10px 0}main{max-width:none;margin:0}.section,.card,.module{break-inside:avoid;box-shadow:none}.tablewrap{overflow:visible}details{display:block}summary{display:none}}
'''

body=[]
mode=a.mode
if mode == 'phase1':
    subtitle='Fase 1: QC, identificación taxonómica y caracterización de aislados'
elif mode == 'phase2':
    subtitle='Fase 2: comparación genómica, SNP, sensibilidad ONT y filogenia'
else:
    subtitle='Informe integrado: desde el aislado hasta la relación genómica'
body.append('<header><h1>Pipeline de WGS-ONT para análisis de clonalidad bacteriana</h1><p>'+E(subtitle)+'</p></header><main>')
body.append('<div class="cards">'+''.join(cards)+'</div>')
if mode in {'phase1','final'}:
    body.append('<section class="section"><h2>1. QC y preprocesado</h2>'+table(qc,['sample','reads','bases','mean_length','median_length','n50','mean_q','assembly_contigs','assembly_total_bp','assembly_n50_bp'],{'sample':'Muestra','reads':'Lecturas','bases':'Bases','mean_length':'Longitud media','median_length':'Mediana','n50':'N50 lecturas','mean_q':'Q media','assembly_contigs':'Contigs ensamblado','assembly_total_bp':'Ensamblado total (bp)','assembly_n50_bp':'N50 ensamblado (bp)'})+'</section>')
    body.append('<section class="section"><h2>2. Identificación taxonómica</h2><p class="section-note">Resultados disponibles de identificación y concordancia de especie.</p>'+tax_html+'</section>')
    body.append('<section class="section"><h2>3. Caracterización del aislado</h2>'+char_html+'<h3>Resistencia antimicrobiana</h3>'+amr_html+'<h3>Factores de virulencia</h3>'+vir_html+'<h3>Plásmidos</h3>'+plas_html+'</section>')
if mode in {'phase2','final'}:
    n=1 if mode == 'phase2' else 4
    body.append(f'<section class="section {"pdf-landscape" if mode == "final" else ""}"><h2>{n}. Comparación genómica y distancia SNP</h2>'+snp_html+cmp_html+'</section>')
    body.append(f'<section class="section {"pdf-landscape" if mode == "final" else ""}"><h2>{n+1}. Comparación de ramas ({branches_label})</h2><div class="notice">Las ramas basadas en motivos de metilación son análisis de sensibilidad. Con FASTQ sin señal cruda no se demuestra metilación.</div>'+four_html+gatk_html+'</section>')
    body.append(f'<section class="section {"pdf-landscape" if mode == "final" else ""}"><h2>{n+2}. Artefactos ONT y metilación</h2><h3>Disponibilidad de señal</h3>'+meth_html+'<h3>Contextos potencialmente artefactuales</h3>'+art_html+'</section>')
    body.append(f'<section class="section"><h2>{n+3}. Filogenia y agrupación</h2>'+tree_html+'</section>')
trace_n = 4 if mode == 'phase1' else (5 if mode == 'phase2' else 8)
if a.format == 'html':
    body.append(f'<section class="section"><h2>{trace_n}. Trazabilidad técnica</h2><p class="section-note">Salidas completas conservadas para auditoría; permanecen plegadas para no interferir con la lectura del informe.</p>'+tech_html+'</section>')
if params_html and mode in {'phase2','final'}:
    params_n = trace_n + (1 if a.format == 'html' else 0)
    body.append(f'<section class="section"><h2>{params_n}. Parámetros de la Fase 2</h2>'+params_html+'</section>')
body.append('</main>')

out='<!doctype html><html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Informe WGS-ONT de clonalidad bacteriana</title><style>'+css+'</style></head><body>'+''.join(body)+'</body></html>'
if a.format == 'pdf':
    if mode != 'final':
        ap.error('El formato PDF está disponible únicamente para el informe final')
    try:
        from weasyprint import HTML, CSS
    except ImportError as exc:
        raise SystemExit('ERROR: falta WeasyPrint. Instala con: python3 -m pip install weasyprint') from exc
    # Índice exclusivo del PDF: enlaces y páginas resueltas por WeasyPrint.
    # No altera la salida HTML ni el contenido de los capítulos.
    section_titles = re.findall(r'<section class="section(?: pdf-landscape)?"><h2>([^<]+)</h2>', out)
    toc_items = []
    for index, heading in enumerate(section_titles, start=1):
        section_id = f"capitulo-{index}"
        clean_heading = re.sub(r"^\d+\.\s*", "", heading)
        toc_items.append(f'<li><a href="#{section_id}">{clean_heading}</a></li>')
    counter = iter(range(1, len(section_titles) + 1))
    out = re.sub(r'<section class="section(?: pdf-landscape)?">',
                 lambda m: m.group(0)[:-1] + f' id="capitulo-{next(counter)}">', out)
    toc = '<nav class="pdf-toc"><h2>Índice</h2><ol>' + ''.join(toc_items) + '</ol></nav>'
    # Portada dinámica, índice y tarjetas resumen en páginas separadas.
    # El nombre de estudio se obtiene del directorio; nunca se presenta como
    # brote confirmado por defecto.
    study_id = summary_path.parent.parent.name
    study_label = study_name().replace('_', ' ')
    cover_image = summary_path.parent.parent.parent.parent / 'Informe genómico de clonalidad bacteriana.png'
    # Ubicación habitual: <pipeline>/validation/<study>/results/<summary>
    if not cover_image.is_file():
        cover_image = summary_path.parent.parent.parent / 'Informe genómico de clonalidad bacteriana.png'
    cover_style = ''
    if cover_image.is_file():
        from urllib.parse import quote
        cover_style = f'background-image: linear-gradient(90deg, rgba(255,255,255,.20),rgba(255,255,255,.02)), url("{cover_image.as_uri()}");'
    cover = (f'<div class="pdf-cover">'
             f'<div class="pdf-cover-kicker">WGS-ONT PIPELINE</div>'
             f'<div class="pdf-cover-small">ANÁLISIS DE CLONALIDAD BACTERIANA</div>'
             f'<h1>Caracterización genómica<br>y análisis de clonalidad<br>bacteriana</h1>'
             f'<p class="pdf-cover-subtitle">Informe integrado: desde el aislado hasta la relación genómica</p>'
             f'<div class="pdf-cover-art" style="{cover_style}"></div>'
             f'<div class="pdf-cover-metadata"><div class="pdf-cover-key">ESTUDIO / BROTE</div>'
             f'<div class="pdf-cover-study">{E(study_label)}</div>'
             f'<div class="pdf-cover-key">FECHA DE GENERACIÓN</div>'
             f'<div>{datetime.now().strftime("%d/%m/%Y")}</div>'
             f'<div class="pdf-cover-key">IDENTIFICADOR TÉCNICO</div>'
             f'<div class="pdf-cover-id">{E(study_id)}</div></div>'
             f'<div class="pdf-cover-waves"></div></div>')
    # Conservar el header y las tarjetas del HTML; reubicarlos solo en PDF.
    out = out.replace('</header><main>', '</header><main>' + cover + toc, 1)
    out = out.replace('<div class="cards">', '<div class="pdf-summary"><div class="cards">', 1)
    out = out.replace('</div><section class="section', '</div></div><section class="section', 1) if False else out
    cards_start = out.index('<div class="pdf-summary"><div class="cards">')
    first_section = out.index('<section class="section', cards_start)
    out = out[:first_section] + '</div>' + out[first_section:]
    # Los subtítulos extensos deben acompañar a la primera tabla del módulo.
    for label in ('Resistencia antimicrobiana', 'Factores de virulencia', 'Plásmidos'):
        out = out.replace(f'<h3>{label}</h3><div class="module">',
                          f'<div class="module"><h3 class="subsection-heading">{label}</h3>', 1)

    # El PDF se genera desde el mismo contenido científico que el HTML, pero
    # con paginación, orientación mixta y tablas específicas para impresión.
    print_css = r"""
    @page { size: A4 portrait; margin: 14mm 13mm 16mm;
            @bottom-right { content: 'Página ' counter(page) ' de ' counter(pages);
                            color: #647789; font-size: 8pt; } }
    @page landscape-pages { size: A4 landscape; margin: 13mm 12mm 15mm;
            @bottom-right { content: 'Página ' counter(page) ' de ' counter(pages);
                            color: #647789; font-size: 8pt; } }
    @page portrait-pages { size: A4 portrait; margin: 14mm 13mm 16mm;
            @bottom-right { content: 'Página ' counter(page) ' de ' counter(pages);
                            color: #647789; font-size: 8pt; } }
    @page cover-page { size: A4 portrait; margin: 0; @bottom-right { content: none; } }
    .pdf-cover { page: cover-page; height: 297mm; width: 210mm; padding: 19mm 17mm;
                 position: relative; overflow: hidden; break-after: page; page-break-after: always;
                 color: #0b3156; background: #fff; }
    .pdf-cover-kicker { font-size: 11pt; font-weight: 700; letter-spacing: 3px; color: #16669a; }
    .pdf-cover-small { font-size: 8pt; letter-spacing: 2px; margin-top: 2mm; }
    .pdf-cover h1 { font-size: 24pt; line-height: 1.18; margin: 27mm 0 5mm; position: relative; z-index: 2; }
    .pdf-cover-subtitle { font-size: 11pt; color: #506780; width: 120mm; position: relative; z-index: 2; }
    .pdf-cover-art { position: absolute; right: 0; top: 51mm; width: 93mm; height: 175mm;
                     background-size: 210mm 297mm; background-position: right center;
                     background-repeat: no-repeat; opacity: .78; }
    .pdf-cover-metadata { position: absolute; top: 150mm; left: 17mm; width: 110mm;
                           font-size: 9pt; z-index: 2; overflow-wrap: anywhere; }
    .pdf-cover-key { font-size: 7pt; font-weight: 700; letter-spacing: 1.2px;
                      margin-top: 9mm; margin-bottom: 2mm; color: #416481; }
    .pdf-cover-study { font-size: 14pt; font-weight: 700; }
    .pdf-cover-id { font-size: 8pt; }
    .pdf-cover-waves { position: absolute; left: -10mm; bottom: 9mm; width: 230mm; height: 18mm;
                       background: linear-gradient(165deg,#cfe3f1 20%,#3b87b8 52%,#0a5487 83%);
                       transform: skewY(-3deg); opacity: .85; }
    .pdf-summary { page: portrait-pages; break-after: page; page-break-after: always; }
    body > header { display: none; }
    .pdf-toc { page: portrait-pages; break-after: page; page-break-after: always; }
    .section { page: portrait-pages; break-before: page !important; page-break-before: always; }
    .pdf-toc { margin: 0 0 6mm; break-inside: avoid; }
    .pdf-toc h2 { font-size: 13pt; color: #075985; margin-bottom: 3mm; }
    .pdf-toc ol { margin: 0; padding-left: 7mm; }
    .pdf-toc li { margin: 1.6mm 0; font-size: 9pt; }
    .pdf-toc a { color: #17324d; text-decoration: none; }
    .pdf-toc a::after { content: leader('.') target-counter(attr(href), page); }
    .pdf-summary .cards { margin-top: 12mm; }
    .section.pdf-landscape { page: landscape-pages; }
    html, body { overflow: visible !important; }
    body { background: white; font-family: 'DejaVu Sans', sans-serif; font-size: 7pt; line-height: 1.20; }
    header { background: white !important; color: #17324d !important;
             padding: 0 0 10px; }
    header h1 { font-size: 16pt; }
    main { max-width: none; margin: 0; padding: 0; }
    .cards { display: grid !important; grid-template-columns: repeat(4, minmax(0, 1fr)) !important;
             gap: 2mm !important; margin: 8px 0; width: 100%; }
    .card { display: block !important; min-width: 0; width: auto !important;
            margin: 0 !important; padding: 6px; break-inside: avoid; }
    .card-title { font-size: 6pt; letter-spacing: 0; }
    .card-value { font-size: 6.1pt; overflow-wrap: anywhere !important; word-break: normal !important;
                  hyphens: none !important; }
    .section { padding: 8px 0; margin: 10px 0; border: none;
               break-inside: auto !important; }
    .section h2, .section h3, .module-head { break-after: avoid !important; page-break-after: avoid; }
    .section h2 + .tablewrap, .section h3 + .tablewrap,
    .section h2 + .section-note, .section h3 + .module { break-before: avoid; }
    thead { break-after: avoid !important; }
    thead tr { break-after: avoid !important; }
    tbody tr:first-child { break-before: avoid !important; }
    .tablewrap { orphans: 2; widows: 2; }
    .section h2 { font-size: 12pt; margin-bottom: 6px; }
    .section h3 { font-size: 8pt; margin: 5px 0 3px; }
    .subsection-heading { break-after: avoid !important; page-break-after: avoid !important; }
    .module-head h3 { font-size: 7pt; }
    .module-head { break-after: avoid !important; page-break-after: avoid !important; }
    .module { break-inside: auto !important; padding: 5px; margin: 4px 0; }
    .tablewrap { overflow: visible !important; border: none; }
    table { width: 100% !important; min-width: 0 !important;
            table-layout: auto; border-collapse: collapse; }
    .substitution-spectrum { min-width: 43mm; white-space: nowrap !important;
                             overflow-wrap: normal !important; word-break: normal !important; }
    thead { display: table-header-group; }
    tr { break-inside: avoid; }
    th, td { white-space: normal !important; max-width: none;
             overflow-wrap: anywhere; word-break: break-word;
             font-size: 5pt; line-height: 1.13; padding: 1.6px 2px; }
    th { white-space: normal !important; font-size: 5.5pt; font-weight: 700; }
    .substitution-spectrum { font-size: 5pt !important; }
    .tree { overflow: visible !important; break-inside: avoid; }
    .tree svg { width: 100%; min-width: 0; max-height: 125mm; }
    details { display: none; }
    .notice { break-inside: avoid; font-size: 6pt; }
    .section-note { font-size: 6pt; margin: 0 0 6px; }
    .module-head, .subsection-heading { orphans: 2; widows: 2; }
    .tablewrap { margin-top: 2px; }

    .pdf-toc h2 { font-size: 12pt; }
    .pdf-toc li { font-size: 7pt; }
    
    """
    # El menú puede solicitar results/characterization.pdf, pero el informe
    # definitivo se escribe exclusivamente con el nombre del estudio/brote.
    requested_output = Path(a.output_html)
    output = requested_output.with_name(f'{report_stem()}.pdf')
    output.parent.mkdir(parents=True, exist_ok=True)
    HTML(string=out, base_url=str(summary_path.parent)).write_pdf(
        str(output), stylesheets=[CSS(string=print_css)])
    # Eliminar el archivo genérico antiguo, si existe, sin crear enlaces.
    if requested_output != output and (requested_output.is_file() or requested_output.is_symlink()):
        requested_output.unlink()
    print(output)
else:
    requested_output = Path(a.output_html)
    output = (requested_output.with_name(f'{report_stem()}.html')
              if a.mode == 'final' else requested_output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(out, encoding='utf-8')
    if a.mode == 'final' and requested_output != output and (requested_output.is_file() or requested_output.is_symlink()):
        requested_output.unlink()
    print(output)
