#!/usr/bin/env python3
"""Bridge published Nextflow outputs to the existing legacy HTML/PDF report generators."""
import argparse
import html
import subprocess
import sys
import webbrowser
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run_dir', type=Path)
    ap.add_argument('--mode', choices=['phase1', 'phase2', 'final'], default='phase1')
    args = ap.parse_args()
    run = args.run_dir.resolve()
    outputs = run / 'outputs'
    sheet = run / 'samplesheet.tsv'
    if not sheet.is_file():
        raise SystemExit(f'No existe {sheet}')
    # Read published results in place. No report_workspace and no file copies.
    characterized = outputs / 'characterization'
    if not characterized.is_dir() or not list(characterized.glob('*.characterization.tsv')):
        raise SystemExit('ERROR: no hay resultados de caracterización para generar el informe.')
    phase2 = outputs / 'phase2' / 'core_snp'
    if args.mode in ('phase2', 'final') and not phase2.is_dir():
        raise SystemExit('ERROR: no existen resultados SNP; no se genera informe de fase 2/final.')
    reports = run / 'reports'
    reports.mkdir(parents=True, exist_ok=True)
    summary = reports / 'pipeline_summary.json'
    subprocess.run([sys.executable, str(ROOT / 'bin/pipeline_summary.py'), str(run), str(summary), '--nextflow-run'], check=True)
    output = reports / f'{run.name}_{args.mode}.html'
    proc = subprocess.run([sys.executable, str(ROOT / 'bin/render_report.py'), str(summary), str(output), '--mode', args.mode], check=True, text=True, capture_output=True)
    actual = Path(proc.stdout.strip().splitlines()[-1]) if proc.stdout.strip() else output
    if not actual.is_file():
        raise SystemExit(f'ERROR: el generador no produjo el informe esperado: {actual}')
    if actual.resolve() != output.resolve():
        actual.replace(output)
        actual = output
    # Identificador del estudio visible dentro del HTML y en el título del navegador.
    page = actual.read_text(encoding='utf-8')
    identifier = html.escape(run.name)
    label = {'phase1': 'Fase 1', 'phase2': 'Fase 2', 'final': 'Informe final'}[args.mode]
    banner = (f'<div style="padding:12px 20px;border-bottom:1px solid #bbb;'
              f'font-family:Arial,sans-serif;font-size:14px">'
              f'<strong>Estudio:</strong> {identifier} &nbsp;|&nbsp; '
              f'<strong>Informe:</strong> {label}</div>')
    if '<body' in page.lower():
        import re
        page = re.sub(r'(<body\b[^>]*>)', lambda m: m.group(1) + banner, page, count=1, flags=re.I)
    else:
        page = banner + page
    actual.write_text(page, encoding='utf-8')
    print(f'Informe HTML: {actual}')
    # Abrir el informe automáticamente, sin impedir su generación en entornos sin navegador.
    try:
        if not webbrowser.open(actual.resolve().as_uri(), new=2):
            print('AVISO: no se pudo abrir el navegador automáticamente; el HTML está guardado.')
    except Exception as exc:
        print(f'AVISO: no se pudo abrir el navegador automáticamente: {exc}')

if __name__ == '__main__':
    main()
