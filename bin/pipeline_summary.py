#!/usr/bin/env python3
import argparse,csv,glob,json,os,re
import yaml
from species.registry import get_species_typing

def read_tsv(fn):
    with open(fn, encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def top_bracken(fn):
    rows=read_tsv(fn)
    if not rows: return None,None
    def score(r):
        try: return float(r.get("fraction_total_reads") or 0)
        except Exception: return 0.0
    r=max(rows,key=score)
    return r.get("name") or r.get("taxonomy_name"), 100.0*score(r)

p=argparse.ArgumentParser(); p.add_argument('run_dir'); p.add_argument('output_json'); p.add_argument('--nextflow-run', action='store_true', help='Read Nextflow outputs directly, without a report workspace'); a=p.parse_args()
run_base=os.path.abspath(a.run_dir)
phase1_base=os.path.join(run_base,'outputs','phase1') if a.nextflow_run else None
char_base=os.path.join(run_base,'outputs','characterization') if a.nextflow_run else None
core_base=os.path.join(run_base,'outputs','phase2','core_snp') if a.nextflow_run else None

out={'run_dir':os.path.abspath(a.run_dir),'qc':[],'characterization':[],'methylation':[],
     'pairwise':[],'four_branch':[],'tree':None,'sample_metadata':{},'technical_trace':[]}

# Human-readable A/B/C labels come from study.yaml; technical sample IDs never change.
study_yaml=os.path.join(a.run_dir,'study.yaml')
if os.path.exists(study_yaml):
    try:
        meta=yaml.safe_load(open(study_yaml,encoding='utf-8')) or {}
        for sid,rec in (meta.get('samples') or {}).items():
            order=int(rec.get('temporal_order') or 0)
            n=order; label=''
            while n>0:
                n,rem=divmod(n-1,26); label=chr(65+rem)+label
            out['sample_metadata'][sid]={'label':label or '?','temporal_order':order,'baseline':bool(rec.get('baseline'))}
        out['phase2_reference']=meta.get('phase2_reference') or {}
    except Exception:
        pass

def assembly_stats(fasta):
    """Calculate assembly metrics directly from Canu FASTA (no reassembly)."""
    lengths = []
    current = 0
    try:
        with open(fasta, encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if line.startswith('>'):
                    if current:
                        lengths.append(current)
                    current = 0
                else:
                    current += len(line.strip())
        if current:
            lengths.append(current)
    except OSError:
        return None
    if not lengths:
        return None
    lengths.sort(reverse=True)
    total = sum(lengths)
    cumulative = 0
    n50 = 0
    for length in lengths:
        cumulative += length
        if cumulative >= total / 2:
            n50 = length
            break
    return {'assembly_contigs': len(lengths),
            'assembly_total_bp': total,
            'assembly_n50_bp': n50}

for fn in (glob.glob(os.path.join(phase1_base,'*.qc.tsv')) if a.nextflow_run else glob.glob(os.path.join(a.run_dir,'samples/*/*.qc.tsv'))):
    for row in read_tsv(fn):
        sid = row.get('sample') or os.path.basename(fn).removesuffix('.qc.tsv')
        asm_dir = os.path.join(char_base if a.nextflow_run else os.path.dirname(fn), sid + '.characterization')
        fasta = next((f for f in (os.path.join(asm_dir, 'flye', 'assembly.fasta'),
                                  os.path.join(asm_dir, 'canu', sid + '.contigs.fasta'))
                      if os.path.isfile(f)), '')
        if fasta:
            metrics = assembly_stats(fasta)
            if metrics:
                row.update(metrics)
        out['qc'].append(row)

for fn in (glob.glob(os.path.join(char_base,'*.characterization.tsv')) if a.nextflow_run else glob.glob(os.path.join(a.run_dir,'samples/*/*.characterization.tsv'))):
    sample=os.path.basename(fn).replace('.characterization.tsv','')
    rows=read_tsv(fn)
    vals={r['field']:r['value'] for r in rows if r.get('field')}

    # If a corrected/validated ECTyper output.tsv exists in the characterization
    # directory, prefer that structured result over an older failed compact log.
    ect=os.path.join(char_base if a.nextflow_run else os.path.dirname(fn),sample+'.characterization','ectyper','output.tsv')
    if os.path.exists(ect):
        erows=read_tsv(ect)
        if erows:
            e=erows[0]
            vals['ectyper_status']='OK'
            vals['ectyper_structured_json']=json.dumps(e,ensure_ascii=False)

    # Prefer the native AMRFinderPlus TSV over the compact/flattened value
    # stored in the characterization TSV.
    amr=os.path.join(char_base if a.nextflow_run else os.path.dirname(fn),sample+'.characterization','amrfinder','output.tsv')
    if os.path.exists(amr):
        arows=read_tsv(amr)
        if arows:
            vals['amrfinderplus_status']='OK'
            vals['amrfinderplus_structured_json']=json.dumps(arows,ensure_ascii=False)
            vals['amrfinderplus_output']=amr

    bfn=os.path.join(phase1_base if a.nextflow_run else os.path.dirname(fn),sample+'.bracken.species.tsv')
    if os.path.exists(bfn):
        bsp,bpct=top_bracken(bfn)
        if bsp:
            vals['bracken_species']=bsp
            vals['bracken_pct']=f"{bpct:.3f}"
    # CGE spaTyper: read native results, including validated runs created before
    # spa was integrated into characterize_isolate.py. Do not rerun any analyses.
    sp_name = (vals.get('expected_species') or vals.get('kraken_species') or '').strip().casefold()
    if sp_name == 'staphylococcus aureus':
        sample_dir = char_base if a.nextflow_run else os.path.dirname(fn)
        spa_candidates = [
            os.path.join(sample_dir, sample+'.characterization', 'spa_typing', 'spaType_results.tsv'),
            os.path.join(sample_dir, 'spa_typing', 'spaType_results.tsv'),
        ]
        for spa_file in spa_candidates:
            if not os.path.isfile(spa_file):
                continue
            try:
                with open(spa_file, encoding='utf-8', errors='replace') as sf:
                    spa_lines = sf.readlines()
            except OSError:
                continue
            spa_hit = None
            for spa_line in spa_lines:
                if not spa_line.strip() or spa_line.startswith('#'):
                    continue
                spa_cols = spa_line.rstrip('\r\n').split('\t')
                if len(spa_cols) >= 5 and re.fullmatch(r't\d+', spa_cols[0].strip()):
                    spa_hit = spa_cols
                    break
            if spa_hit:
                vals.update(spa_status='OK', spa_result=spa_hit[0],
                            spa_type=spa_hit[0], spa_repeats=spa_hit[1],
                            spa_contig=spa_hit[2], spa_position=spa_hit[3],
                            spa_orientation=spa_hit[4], spa_result_file=spa_file)
                break

    # Normalize species-specific typing once, without modifying primary outputs.
    typing_species = vals.get('expected_species') or vals.get('kraken_species') or ''
    vals['typing_normalized'] = get_species_typing(typing_species, vals)
    vals={'sample':sample,**vals}
    out['characterization'].append(vals)

for fn in (glob.glob(os.path.join(char_base,'*.methylation.tsv')) if a.nextflow_run else glob.glob(os.path.join(a.run_dir,'samples/*/*.methylation.tsv'))):
    out['methylation'] += read_tsv(fn)

pw=os.path.join(core_base if a.nextflow_run else a.run_dir,'selected_reference_comparison.tsv')
if os.path.exists(pw): out['pairwise']=read_tsv(pw)

four_seen=set()
for pat in (os.path.join(core_base if a.nextflow_run else os.path.join(a.run_dir,'comparisons','core_snp'),'ref_*','pairs','*.four_branch_comparison.tsv'),
            os.path.join(a.run_dir,'ref_*','pairs','*.four_branch_comparison.tsv')):
    for fn in glob.glob(pat):
        if fn not in four_seen:
            out['four_branch'] += read_tsv(fn); four_seen.add(fn)


# Technical traceability: inventory real Phase-2 files without altering analysis outputs.
# Prefer the frozen study reference X; fall back to all completed ref_* directories only
# when phase2_reference is absent (e.g. an older run).
sample_dirs=(sorted(glob.glob(os.path.join(char_base,'*.characterization.tsv'))) if a.nextflow_run else sorted(glob.glob(os.path.join(a.run_dir,'samples','*'))))
core_roots=([core_base] if a.nextflow_run else [os.path.join(a.run_dir,'comparisons','core_snp'), a.run_dir])
fixed_acc=(out.get('phase2_reference') or {}).get('accession') or ''
fixed_dirs=[os.path.join(base,'ref_'+fixed_acc) for base in core_roots] if fixed_acc else []
ref_dirs=[p for p in fixed_dirs if os.path.isdir(p)]
if not ref_dirs:
    ref_dirs=[]
    for base in core_roots:
        ref_dirs.extend(glob.glob(os.path.join(base,'ref_*')))
    ref_dirs=sorted(set(ref_dirs))

for sdir in sample_dirs:
    sid=(os.path.basename(sdir).removesuffix('.characterization.tsv') if a.nextflow_run else os.path.basename(sdir))
    rec={'sample':sid}
    patterns={
        'clean_fastq':([os.path.join(phase1_base,sid+'.clean.fastq.gz')] if a.nextflow_run else [os.path.join(sdir,sid+'.clean.fastq.gz')]),
        'bam':sum(([os.path.join(rdir,sid,sid+'.sorted.bam'),
                    os.path.join(rdir,sid,sid+'.bam')] for rdir in ref_dirs),[]),
        'callable_bed':[os.path.join(rdir,sid,sid+'.callable.bed') for rdir in ref_dirs],
        'bcftools_vcf':[os.path.join(rdir,sid,sid+'.vcf.gz') for rdir in ref_dirs],
        'clair3_vcf':sum(([os.path.join(rdir,sid,'clair3','merge_output.vcf.gz'),
                           os.path.join(rdir,sid,'clair3','phased_merge_output.vcf.gz'),
                           os.path.join(rdir,sid,'clair3','pileup.vcf.gz')] for rdir in ref_dirs),[])
    }
    for key,candidates in patterns.items():
        hits=[p for p in candidates if os.path.isfile(p)]
        rec[key]=hits[0] if hits else ''
    out['technical_trace'].append(rec)

# Tabla comparada A/B/C/D y parámetros de la fase 2 (solo si existen; no altera nada más).
out['distancias_comparadas']=[]
for rdir in ref_dirs:
    fn=os.path.join(rdir,'distancias_comparadas.tsv')
    if os.path.isfile(fn):
        out['distancias_comparadas']+=[{'reference':os.path.basename(rdir).removeprefix('ref_'),**r} for r in read_tsv(fn)]
pp=os.path.join(core_base if a.nextflow_run else a.run_dir,'phase2_parameters.tsv')
out['phase2_parameters']=read_tsv(pp) if os.path.isfile(pp) else []

tree=os.path.join(core_base if a.nextflow_run else a.run_dir,'snp_tree.nwk')
if os.path.exists(tree): out['tree']=open(tree,encoding='utf-8').read().strip()

with open(a.output_json,'w',encoding='utf-8') as f:
    json.dump(out,f,indent=2,ensure_ascii=False)
