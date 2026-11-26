#!/usr/bin/env python3
"""Menú independiente del piloto Nextflow para WGS bacteriano.

No importa ni modifica el pipeline original de bin/clonal_wgs.py.
Opciones: nuevo estudio, añadir muestras a un estudio existente (reutilizando la
Fase 1 ya calculada), relanzar la Fase 2, abrir los informes HTML de un estudio y
regenerarlos sin volver a ejecutar análisis.

Todas las preguntas, salvo elegir FASTQ o estudio, tienen un valor por defecto que se
aplica solo si pasan CLONAL_MENU_TIMEOUT segundos sin respuesta (300 por defecto; 0 = sin límite).
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import webbrowser
from datetime import datetime
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
VALIDATION = PROJECT / 'data' / 'validation'
OUTPUT_ROOT = PROJECT / 'results' / 'nextflow_runs'
# Perfil de recursos de Nextflow: 'trabajo' (uso diario) o 'completo' (equipo libre).
#   CLONAL_PROFILE=completo python nextflow_menu.py
PROFILE = os.environ.get('CLONAL_PROFILE', 'trabajo')
if PROFILE not in ('trabajo', 'completo'):
    raise SystemExit(f"CLONAL_PROFILE debe ser 'trabajo' o 'completo' (recibido: {PROFILE!r})")
FASTQ_SUFFIXES = ('.fastq.gz', '.fq.gz', '.fastq', '.fq')
SPECIES_BY_FOLDER = {
    'escherichia_coli': 'Escherichia coli',
    'klebsiella_pneumoniae': 'Klebsiella pneumoniae',
    'staphylococcus_aureus': 'Staphylococcus aureus',
    'staphylococcus aureus': 'Staphylococcus aureus',
    'escherichia coli': 'Escherichia coli',
    'klebsiella pneumoniae': 'Klebsiella pneumoniae',
}
UUID_RE = re.compile(r'[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}')
try:
    TIMEOUT = max(0, int(os.environ.get('CLONAL_MENU_TIMEOUT', '300')))
except ValueError:
    TIMEOUT = 300


# ---------------------------------------------------------------------------
# Preguntas con valor por defecto y tiempo de espera
# ---------------------------------------------------------------------------

def _fmt_timeout() -> str:
    return f'{TIMEOUT // 60} min' if TIMEOUT % 60 == 0 else f'{TIMEOUT} s'


def _auto_note() -> str:
    """Texto para las confirmaciones: avisa de que se lanzará solo si hay temporizador."""
    return f' (sin respuesta en {_fmt_timeout()} se lanza)' if TIMEOUT else ''


def timed_input(prompt: str, timeout: int | None) -> str:
    """input() con límite de tiempo (Unix). Lanza TimeoutError si expira."""
    if not timeout or not hasattr(signal, 'SIGALRM'):
        return input(prompt)

    def _expired(signum, frame):
        raise TimeoutError

    previous = signal.signal(signal.SIGALRM, _expired)
    signal.alarm(timeout)
    try:
        return input(prompt)
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)


def ask_text(prompt: str, default: str = '', timed: bool = True) -> str:
    """Texto libre. ENTER o tiempo agotado = valor por defecto."""
    try:
        answer = timed_input(prompt, TIMEOUT if timed else None).strip()
    except TimeoutError:
        print(f'\n[sin respuesta en {_fmt_timeout()}: se usa «{default or "automático"}»]')
        return default
    return answer or default


def ask_choice(title: str, options: list[str], default: int | None = 1, timed: bool = True) -> int:
    """Menú numerado. Solo acepta números válidos; devuelve el elegido (1..n)."""
    print(title)
    for i, text in enumerate(options, 1):
        print(f'  {i}) {text}' + ('   [por defecto]' if i == default else ''))
    prompt = f'Opción [{default}]: ' if default else 'Opción: '
    while True:
        try:
            raw = timed_input(prompt, TIMEOUT if (timed and default) else None).strip()
        except TimeoutError:
            print(f'\n[sin respuesta en {_fmt_timeout()}: se elige {default}) {options[default - 1]}]')
            return default
        if not raw and default:
            return default
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return int(raw)
        print(f'Respuesta no válida: escribe un número entre 1 y {len(options)}.')


def ask_yes_no(question: str, default_yes: bool = True, timed: bool = True) -> bool:
    return ask_choice(question, ['Sí', 'No'], default=1 if default_yes else 2, timed=timed) == 1


def ask_ont() -> str:
    n = ask_choice('Generación de datos ONT:',
                   ['Moderna (ensamblaje con Flye)', 'Antigua (ensamblaje con Canu)'], default=1)
    return 'modern' if n == 1 else 'legacy'


def clair3_models_dir() -> Path:
    """Carpeta de modelos de Clair3 (CLAIR3_ENV_PREFIX o el entorno conda habitual)."""
    prefix = os.environ.get('CLAIR3_ENV_PREFIX') or str(Path.home() / 'miniforge3' / 'envs' / 'clair3_env')
    return Path(prefix) / 'bin' / 'models'


def ask_clair3() -> tuple[bool, str] | None:
    """Rama Clair3 opcional. Devuelve (activar, modelo) o None si hay un error."""
    if not ask_yes_no('¿Añadir rama Clair3 (llamador de variantes, validación ONT)?', default_yes=False):
        return False, 'auto'
    models_dir = clair3_models_dir()
    installed = sorted(p.name for p in models_dir.iterdir() if p.is_dir()) if models_dir.is_dir() else []
    options = ['Automático (se deduce del nombre o cabecera de las lecturas; si no se puede, se omite Clair3)']
    options += installed
    options += ['Escribir la ruta de un modelo']
    n = ask_choice('Modelo de Clair3 (debe corresponder a la química y al basecalling de tus lecturas):',
                   options, default=1)
    if n == 1:
        return True, 'auto'
    if n == len(options):
        raw = ask_text('Ruta al directorio del modelo: ', '', timed=False)
        model = Path(raw).expanduser() if raw else None
        if not model or not model.is_dir():
            print('ERROR: no existe el directorio de modelo indicado. Cancelado.')
            return None
        return True, str(model.resolve())
    return True, str((models_dir / installed[n - 2]).resolve())


def ask_phase2_options() -> tuple[str, bool, str, bool, str] | None:
    """Referencia, GATK y Clair3 de la Fase 2. Devuelve None si hay un error."""
    print('\nReferencia fija (opcional). Escribe una de estas opciones:')
    print('  - Accesión de NCBI, p. ej. GCF_000008865.2')
    print('  - Ruta a un archivo FASTA local, p. ej. /ruta/CP143800.fasta')
    print('  - Ruta a una carpeta que contenga un único FASTA')
    print('  - ENTER = selección automática')
    reference = ask_text('Referencia fija: ', '')
    if reference and ('/' in reference or reference.lower().endswith(('.fa', '.fasta', '.fna'))):
        ref_file = Path(reference).expanduser()
        if ref_file.is_dir():
            fastas = sorted(f for f in ref_file.iterdir()
                            if f.is_file() and f.suffix.lower() in ('.fa', '.fasta', '.fna'))
            if len(fastas) != 1:
                print(f'ERROR: hace falta exactamente un FASTA en {ref_file} y hay {len(fastas)}. Cancelado.')
                return None
            ref_file = fastas[0]
        if not ref_file.is_file():
            print(f'ERROR: no existe el FASTA indicado: {ref_file}. Cancelado.')
            return None
        print(f'Referencia local: {ref_file.name}')
        reference = str(ref_file.resolve())
    gatk = ask_yes_no('¿Añadir rama GATK UnifiedGenotyper (validación ONT)?', default_yes=False)
    gatk_jar = ''
    if gatk:
        gatk_jar = ask_text('Ruta completa al GenomeAnalysisTK.jar (GATK 2.6.5): ', '')
        if not gatk_jar or not Path(gatk_jar).is_file():
            print('ERROR: no existe el JAR de GATK indicado. Cancelado.')
            return None
    clair3 = ask_clair3()
    if clair3 is None:
        return None
    return reference, gatk, gatk_jar, clair3[0], clair3[1]


def get_phase2_params(saved: dict) -> tuple[str, bool, str, bool, str] | None:
    """Reutiliza los parámetros de Fase 2 guardados en el estudio, o los pregunta."""
    p = saved.get('phase2_params')
    if isinstance(p, dict):
        ref0 = str(p.get('fixed_reference') or '')
        gatk0 = bool(p.get('gatk', False))
        jar0 = str(p.get('gatk_jar') or '')
        c30 = bool(p.get('clair3', False))
        c3m0 = str(p.get('clair3_model') or 'auto')
        print(f"\nParámetros de Fase 2 del estudio: referencia = {ref0 or 'automática'} | "
              f"GATK = {'sí' if gatk0 else 'no'} | "
              f"Clair3 = {('sí (modelo: ' + c3m0 + ')') if c30 else 'no'}")
        if ask_yes_no('¿Usar los mismos parámetros?', default_yes=True):
            return ref0, gatk0, jar0, c30, c3m0
    return ask_phase2_options()


# ---------------------------------------------------------------------------
# Utilidades de Nextflow / sesión
# ---------------------------------------------------------------------------

def build_cmd(sheet: Path, outdir: Path, ont: str, run_snp: bool, reference: str,
              gatk: bool, gatk_jar: str, clair3: bool = False, clair3_model: str = 'auto',
              resume: str | None = None) -> list[str]:
    """Construye el comando de Nextflow.

    Los flags opcionales solo se añaden si tienen valor: un flag sin valor
    (p. ej. --fixed_reference) lo interpreta Nextflow como el booleano true.
    """
    cmd = ['nextflow', 'run', 'main.nf', '-profile', PROFILE, '--samplesheet', str(sheet),
           '--outdir', str(outdir), '--ont_generation', ont,
           '--run_phase2', str(run_snp).lower(), '--enable_gatk', str(gatk).lower(),
           '--enable_clair3', str(clair3).lower()]
    if reference:
        ref_file = Path(reference).expanduser()
        if ref_file.is_file():
            # FASTA local: la accesión es el nombre del archivo sin extensión.
            cmd += ['--fixed_reference', ref_file.stem,
                    '--fixed_reference_path', str(ref_file.resolve())]
        else:
            cmd += ['--fixed_reference', reference]
    if gatk_jar:
        cmd += ['--gatk_jar', gatk_jar]
    if clair3 and clair3_model and clair3_model != 'auto':
        cmd += ['--clair3_model', clair3_model]
    if resume:
        cmd += ['-resume', resume]
    return cmd


def new_log_path(run_dir: Path) -> Path:
    """Ruta del log de Nextflow: <estudio>/logs/nextflow_<fecha>.log (uno por ejecución)."""
    log_dir = run_dir / 'logs'
    log_dir.mkdir(parents=True, exist_ok=True)
    return log_dir / f'nextflow_{datetime.now():%Y%m%d_%H%M%S}.log'


def session_from_log(log: Path) -> dict:
    """Lee sesión y nombre de la ejecución recién terminada desde su log."""
    info: dict = {}
    if not log.is_file():
        return info
    with log.open(encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if 'session' not in info:
                m = re.search(r'Session UUID: (' + UUID_RE.pattern + ')', line)
                if m:
                    info['session'] = m.group(1)
            if 'run_name' not in info:
                m = re.search(r'Run name: (\S+)', line)
                if m:
                    info['run_name'] = m.group(1)
            if len(info) == 2:
                break
    return info


def read_run_info(run_dir: Path) -> dict:
    path = run_dir / 'run_info.json'
    try:
        return json.loads(path.read_text(encoding='utf-8')) if path.is_file() else {}
    except (OSError, ValueError):
        return {}


def write_run_info(run_dir: Path, **updates) -> None:
    info = read_run_info(run_dir)
    info.update({k: v for k, v in updates.items() if v is not None})
    try:
        (run_dir / 'run_info.json').write_text(
            json.dumps(info, indent=2, ensure_ascii=False), encoding='utf-8')
    except OSError as exc:
        print(f'AVISO: no se pudo guardar run_info.json ({exc}).')


def history_entry(run_dir: Path) -> dict:
    """Para estudios sin run_info.json: recupera sesión y ONT de .nextflow/history."""
    hist = PROJECT / '.nextflow' / 'history'
    found: dict = {}
    if not hist.is_file():
        return found
    key = str(run_dir)
    for line in hist.read_text(encoding='utf-8', errors='replace').splitlines():
        if key not in line:
            continue
        parts = line.split('\t')
        m = UUID_RE.search(parts[5]) if len(parts) > 5 else None
        if not m:
            m = UUID_RE.search(line)
        if m:
            found['session'] = m.group(0)
            om = re.search(r'--ont_generation\s+(\S+)', line)
            if om:
                found['ont_generation'] = om.group(1)
    return found


def read_samplesheet(run_dir: Path) -> list[dict]:
    with (run_dir / 'samplesheet.tsv').open(encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def launch_nextflow(cmd: list[str], run_dir: Path) -> int:
    """Lanza Nextflow y guarda la sesión en run_info.json, aunque falle o se cancele."""
    log_file = new_log_path(run_dir)
    # -log es una opción global de Nextflow: va antes de "run".
    cmd = [cmd[0], '-log', str(log_file), *cmd[1:]]
    if PROFILE == 'trabajo':
        # Prioridad baja: los procesos hijos la heredan y el equipo sigue usable.
        prio = ['nice', '-n', '19']
        if shutil.which('ionice'):
            prio += ['ionice', '-c3']
        cmd = [*prio, *cmd]
    try:
        result = subprocess.run(cmd, cwd=PROJECT, check=False)
    except OSError as exc:
        print(f'ERROR al iniciar Nextflow: {exc}')
        return 1
    finally:
        sess = session_from_log(log_file)
        write_run_info(run_dir, session=sess.get('session'), run_name=sess.get('run_name'))
    if result.returncode:
        print(f'Nextflow terminó con error ({result.returncode}). Revisa {log_file}')
    else:
        print(f'Nextflow terminó sin errores. Revisa: {run_dir / "outputs"}')
    return result.returncode


def generate_reports(run_dir: Path, expected_ids: set[str], run_snp: bool, returncode: int) -> None:
    # Informes independientes: la Fase 1 no depende del resultado SNP.
    report_script = PROJECT / 'nextflow_scripts' / 'nf_reports.py'
    characterized = run_dir / 'outputs' / 'characterization'
    completed_ids = {sid for sid in expected_ids
                     if (characterized / f'{sid}.characterization.tsv').is_file()}
    if completed_ids == expected_ids:
        report_result = subprocess.run(
            [sys.executable, str(report_script), str(run_dir), '--mode', 'phase1'],
            cwd=PROJECT, check=False)
        if report_result.returncode:
            print(f'ERROR: no se pudo generar el informe de Fase 1 (código {report_result.returncode}).')
    else:
        print(f'AVISO: caracterización incompleta ({len(completed_ids)}/{len(expected_ids)}); '
              'no se genera informe de Fase 1 completo.')

    phase2 = run_dir / 'outputs' / 'phase2' / 'core_snp'
    if run_snp and phase2.is_dir() and completed_ids == expected_ids and not returncode:
        for mode in ('phase2', 'final'):
            report_result = subprocess.run(
                [sys.executable, str(report_script), str(run_dir), '--mode', mode],
                cwd=PROJECT, check=False)
            if report_result.returncode:
                print(f'ERROR: no se pudo generar el informe {mode} (código {report_result.returncode}).')
    elif run_snp:
        print('AVISO: Fase 2 solicitada pero sin resultados SNP completos; '
              'se conserva el informe de Fase 1, si se pudo generar.')


def nextflow_available() -> bool:
    if not shutil.which('nextflow'):
        print('ERROR: Nextflow no está disponible en el entorno activo.')
        return False
    return True


# ---------------------------------------------------------------------------
# Selección de FASTQ y de estudios (sin tiempo límite: requieren tu respuesta)
# ---------------------------------------------------------------------------

def is_fastq(path: Path) -> bool:
    return path.name.lower().endswith(FASTQ_SUFFIXES)


def sample_id(path: Path) -> str:
    name = path.name
    for ext in FASTQ_SUFFIXES:
        if name.lower().endswith(ext):
            name = name[:-len(ext)]
            break
    return re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('._-')


def choose_fastqs(exclude_ids: set[str] | None = None) -> list[Path]:
    print('\n=== SELECCIONAR FASTQ ===')
    default_dir = str(VALIDATION)
    raw_dir = ask_text(f'Carpeta con los FASTQ (se buscan también en subcarpetas) [{default_dir}]: ',
                       default_dir, timed=False)
    folder = Path(raw_dir).expanduser().resolve()
    if not folder.is_dir():
        print(f'ERROR: no existe la carpeta {folder}')
        return []
    found = sorted(
        (p.resolve() for p in folder.rglob('*') if p.is_file() and is_fastq(p)),
        key=str,
    )
    if exclude_ids:
        found = [p for p in found if sample_id(p) not in exclude_ids]
    print(f'Carpeta: {folder}')
    if not found:
        if exclude_ids is not None:
            print('No hay FASTQ nuevos en esa carpeta (los ya incluidos en el estudio se ocultan).')
        else:
            print('No se han encontrado FASTQ en esa carpeta.')
    for i, p in enumerate(found, 1):
        try:
            print(f'{i}) {p.relative_to(folder)}')
        except ValueError:
            print(f'{i}) {p}')
    print('Introduce uno o varios números separados por comas (ej.: 1,2,3)')
    print('T) Todos los FASTQ de la lista')
    print('R) Introducir rutas manualmente, separadas por comas')
    print('0) Volver')
    choice = input('Selección: ').strip().lower()
    if choice in ('0', ''):
        return []
    if choice == 't':
        paths = found
    elif choice == 'r':
        raw = input('Rutas completas, separadas por comas: ').strip()
        paths = [Path(x.strip()).expanduser().resolve() for x in raw.split(',') if x.strip()]
    else:
        try:
            nums = [int(x.strip()) for x in choice.split(',')]
        except ValueError:
            print('Selección no válida.')
            return []
        if not nums or len(set(nums)) != len(nums) or any(n < 1 or n > len(found) for n in nums):
            print('Selección no válida.')
            return []
        paths = [found[n - 1] for n in nums]
    if not paths or len(set(paths)) != len(paths) or any(not p.is_file() or not is_fastq(p) for p in paths):
        print('ERROR: no hay FASTQ válidos, hay duplicados o falta algún archivo.')
        return []
    return paths


def run_created(run_dir: Path) -> str:
    """Marca de creación del estudio (para ordenar aunque el nombre sea personalizado)."""
    created = read_run_info(run_dir).get('created')
    if created:
        return str(created)
    m = re.match(r'\d{8}_\d{6}_\d{6}', run_dir.name)
    if m:
        return m.group(0)
    try:
        return datetime.fromtimestamp(run_dir.stat().st_mtime).strftime('%Y%m%d_%H%M%S_%f')
    except OSError:
        return ''


def list_runs() -> list[Path]:
    if not OUTPUT_ROOT.is_dir():
        return []
    return sorted((p for p in OUTPUT_ROOT.iterdir() if (p / 'samplesheet.tsv').is_file()),
                  key=run_created)


def choose_run(title: str) -> dict | None:
    runs = list_runs()
    if not runs:
        print('No hay estudios anteriores en results/nextflow_runs/.')
        return None
    print(f'\n=== {title} ===')
    infos = []
    for i, run in enumerate(runs, 1):
        try:
            rows = read_samplesheet(run)
        except (OSError, csv.Error):
            rows = []
        ids = {r.get('sample', '') for r in rows}
        species = sorted({r.get('species', '') for r in rows})
        done = sum((run / 'outputs' / 'characterization' / f'{sid}.characterization.tsv').is_file()
                   for sid in ids)
        p2 = 'Fase 2 hecha' if (run / 'outputs' / 'phase2' / 'core_snp').is_dir() else 'sin Fase 2'
        print(f'{i}) {run.name} | {", ".join(species)} | {len(ids)} muestras | Fase 1: {done}/{len(ids)} | {p2}')
        infos.append({'dir': run, 'ids': ids, 'species': species, 'done': done})
    print('0) Volver')
    choice = input('Selección: ').strip()
    if not choice.isdigit() or not 1 <= int(choice) <= len(runs):
        return None
    return infos[int(choice) - 1]


def resolve_session_ont(run_dir: Path) -> tuple[str, str] | None:
    """Sesión de Nextflow y ONT del estudio (run_info.json, .nextflow/history o pidiéndolos)."""
    saved = read_run_info(run_dir)
    hist = history_entry(run_dir)
    session = saved.get('session') or hist.get('session') or ''
    ont = saved.get('ont_generation') or hist.get('ont_generation') or ''
    if not session:
        session = input('No se encontró la sesión de Nextflow de este estudio. '
                        'Pégala (ENTER = cancelar): ').strip()
        if not UUID_RE.fullmatch(session):
            print('Cancelado: sin sesión válida no se puede reutilizar la Fase 1 (se repetiría entera).')
            return None
    if ont not in ('modern', 'legacy'):
        print('No se encontró el ONT del estudio. Debe coincidir con el original '
              'o se repetirá la caracterización.')
        ont = ask_ont()
    return session, ont


# ---------------------------------------------------------------------------
# 1) Nuevo estudio
# ---------------------------------------------------------------------------

def ask_study_name(stamp: str, n_samples: int) -> str:
    """Nombre de la carpeta del estudio: automático (por defecto) o personalizado."""
    auto = f'{stamp}_{n_samples}_muestras'
    n = ask_choice('Nombre de la carpeta del estudio:',
                   [f'Automático ({auto})', 'Poner un nombre'], default=1)
    if n == 1:
        return auto
    while True:
        raw = input('Nombre del estudio (ENTER = automático): ').strip()
        if not raw:
            return auto
        name = re.sub(r'[^A-Za-z0-9._-]+', '_', raw).strip('._-')
        if not name:
            print('Nombre no válido: usa letras, números, guiones o puntos.')
            continue
        if name != raw:
            print(f'  Se usará "{name}" (se sustituyen espacios y caracteres especiales por "_").')
        if (OUTPUT_ROOT / name).exists():
            print(f'  Ya existe un estudio llamado "{name}". Elige otro nombre.')
            continue
        return name


def run_pipeline() -> None:
    fastqs = choose_fastqs()
    if not fastqs:
        return
    rows = []
    used_ids = set()
    last_species = ''
    for fq in fastqs:
        folder_species = SPECIES_BY_FOLDER.get(fq.parent.name.lower(), '')
        default_species = folder_species or last_species
        prompt = (f'Especie esperada para {fq.name} [{default_species}]: ' if default_species
                  else f'Especie esperada para {fq.name}: ')
        species = ask_text(prompt, default_species, timed=bool(folder_species))
        last_species = species or last_species
        sid = sample_id(fq)
        if not species or any(c in species for c in '\t\r\n') or not sid:
            print('ERROR: especie o identificador no válido.')
            return
        if sid in used_ids:
            print(f'ERROR: identificador repetido ({sid}). Selecciona archivos con nombres de muestra únicos.')
            return
        used_ids.add(sid)
        rows.append((sid, species, str(fq), ''))
    print('\nMuestras seleccionadas:')
    for sid, species, fq, _ in rows:
        print(f'  {sid} | {species} | {fq}')
    print('Alcance: taxonomía, caracterización, ensamblaje, SNP (si >=2 aislados), informes.\n')
    ont = ask_ont()
    run_snp = len(rows) >= 2 and len({r[1] for r in rows}) == 1
    if run_snp:
        run_snp = ask_yes_no('¿Ejecutar también Fase 2 SNP?', default_yes=True)
    reference, gatk, gatk_jar, clair3, clair3_model = '', False, '', False, 'auto'
    if run_snp:
        opts = ask_phase2_options()
        if opts is None:
            return
        reference, gatk, gatk_jar, clair3, clair3_model = opts
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    study_name = ask_study_name(stamp, len(rows))
    print('\n--- RESUMEN ---')
    print(f'Estudio: {study_name}')
    print(f'Muestras: {len(rows)} | ONT: {ont} | Fase 2: {"sí" if run_snp else "no"}')
    if run_snp:
        print(f'Referencia: {reference or "automática"} | GATK: {"sí" if gatk else "no"} | '
              f'Clair3: {("sí (" + clair3_model + ")") if clair3 else "no"}')
    if not ask_yes_no('¿Lanzar ahora?' + _auto_note(), default_yes=True):
        print('Cancelado.')
        return
    if not (PROJECT / 'main.nf').is_file():
        print('ERROR: no existe main.nf en la raíz del proyecto.')
        return
    if not (PROJECT / 'nextflow_scripts' / 'nf_preprocess_taxonomy.py').is_file():
        print('ERROR: falta nextflow_scripts/nf_preprocess_taxonomy.py.')
        return
    if not nextflow_available():
        return
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    run_dir = OUTPUT_ROOT / study_name
    run_dir.mkdir(parents=True, exist_ok=False)
    sheet = run_dir / 'samplesheet.tsv'
    with sheet.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(('sample', 'species', 'fastq', 'assembly'))
        writer.writerows(rows)
    write_run_info(run_dir, ont_generation=ont, species=rows[0][1],
                   n_samples=len(rows), created=stamp)
    if run_snp:
        write_run_info(run_dir, phase2_params={'fixed_reference': reference,
                                               'gatk': gatk, 'gatk_jar': gatk_jar,
                                               'clair3': clair3, 'clair3_model': clair3_model})
    cmd = build_cmd(sheet, run_dir / 'outputs', ont, run_snp, reference, gatk, gatk_jar,
                    clair3, clair3_model)
    print(f'\nIniciando Nextflow. Resultados: {run_dir}\n')
    returncode = launch_nextflow(cmd, run_dir)
    generate_reports(run_dir, {row[0] for row in rows}, run_snp, returncode)


# ---------------------------------------------------------------------------
# 2) Añadir muestras a un estudio existente
# ---------------------------------------------------------------------------

def backup_samplesheet(run_dir: Path, stamp: str) -> None:
    shutil.copy2(run_dir / 'samplesheet.tsv', run_dir / f'samplesheet.prev_{stamp}.tsv')


def archive_reports(run_dir: Path, stamp: str) -> None:
    """Copia los informes actuales antes de que se sobrescriban con los del estudio ampliado."""
    reports = run_dir / 'reports'
    files = [p for p in reports.iterdir() if p.is_file()] if reports.is_dir() else []
    if not files:
        return
    dest = reports / f'archivo_{stamp}'
    dest.mkdir(parents=True, exist_ok=True)
    for p in files:
        shutil.copy2(p, dest / p.name)


def append_samples(run_dir: Path, new_rows: list[tuple[str, str, str]]) -> None:
    sheet = run_dir / 'samplesheet.tsv'
    text = sheet.read_bytes().decode('utf-8')
    eol = '\r\n' if '\r\n' in text else '\n'
    with sheet.open(encoding='utf-8', newline='') as fh:
        fieldnames = csv.DictReader(fh, delimiter='\t').fieldnames or ['sample', 'species', 'fastq', 'assembly']
    with sheet.open('a', encoding='utf-8', newline='') as fh:
        if text and not text.endswith('\n'):
            fh.write(eol)
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t',
                                lineterminator=eol, extrasaction='ignore')
        for sid, species, fq in new_rows:
            writer.writerow({'sample': sid, 'species': species, 'fastq': fq, 'assembly': ''})


def add_samples() -> None:
    sel = choose_run('AÑADIR MUESTRAS A UN ESTUDIO EXISTENTE')
    if not sel:
        return
    run_dir, ids, species = sel['dir'], sel['ids'], sel['species']
    if len(ids) < 1 or len(species) != 1 or not species[0]:
        print('ERROR: el estudio debe tener una sola especie definida en su samplesheet.')
        return
    study_species = species[0]
    if sel['done'] != len(ids):
        print(f'AVISO: la Fase 1 del estudio está incompleta ({sel["done"]}/{len(ids)}). '
              'Al reanudar, Nextflow también ejecutará las muestras que falten.')
    resolved = resolve_session_ont(run_dir)
    if resolved is None:
        return
    session, ont = resolved

    new_fastqs = choose_fastqs(exclude_ids=ids)
    if not new_fastqs:
        return
    new_rows: list[tuple[str, str, str]] = []
    for fq in new_fastqs:
        sid = sample_id(fq)
        if not sid or sid in ids or sid in {r[0] for r in new_rows}:
            print(f'Se omite {fq.name}: ya está en el estudio o su identificador se repite ({sid}).')
            continue
        folder_species = SPECIES_BY_FOLDER.get(fq.parent.name.lower(), '')
        if folder_species and folder_species != study_species:
            if not ask_yes_no(f'{fq.name} parece {folder_species} y el estudio es de {study_species}. '
                              '¿Añadirla igualmente?', default_yes=False):
                continue
        new_rows.append((sid, study_species, str(fq)))
    if not new_rows:
        print('No queda ninguna muestra nueva que añadir.')
        return

    saved = read_run_info(run_dir)
    params = get_phase2_params(saved)
    if params is None:
        return
    reference, gatk, gatk_jar, clair3, clair3_model = params
    all_ids = set(ids) | {r[0] for r in new_rows}

    print('\n--- RESUMEN ---')
    print(f'Estudio: {run_dir.name} | Especie: {study_species} | ONT: {ont}')
    print(f'Muestras actuales: {len(ids)} | Nuevas: {", ".join(r[0] for r in new_rows)}')
    print(f'Referencia: {reference or "automática"} | GATK: {"sí" if gatk else "no"} | '
          f'Clair3: {("sí (" + clair3_model + ")") if clair3 else "no"}')
    print('Fase 1: solo las nuevas (las demás se reutilizan). Fase 2: cohorte completa.')
    if not ask_yes_no('¿Añadir y relanzar?' + _auto_note(), default_yes=True):
        print('Cancelado. No se ha modificado nada.')
        return
    if not nextflow_available():
        return

    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    backup_samplesheet(run_dir, stamp)
    archive_reports(run_dir, stamp)
    append_samples(run_dir, new_rows)
    added = list(saved.get('added_samples', [])) + [{'stamp': stamp, 'samples': [r[0] for r in new_rows]}]
    write_run_info(run_dir, session=session, ont_generation=ont, n_samples=len(all_ids),
                   added_samples=added,
                   phase2_params={'fixed_reference': reference, 'gatk': gatk, 'gatk_jar': gatk_jar,
                                  'clair3': clair3, 'clair3_model': clair3_model})
    print(f'\nSamplesheet ampliado (copia anterior: samplesheet.prev_{stamp}.tsv).')
    cmd = build_cmd(run_dir / 'samplesheet.tsv', run_dir / 'outputs', ont, True,
                    reference, gatk, gatk_jar, clair3, clair3_model, resume=session)
    print(f'Reanudando. Resultados: {run_dir}\n')
    returncode = launch_nextflow(cmd, run_dir)
    generate_reports(run_dir, all_ids, True, returncode)
    if returncode:
        print('Si quieres reintentar sin añadir nada más, usa la opción 3 (Relanzar Fase 2).')


# ---------------------------------------------------------------------------
# 3) Relanzar Fase 2 de un estudio
# ---------------------------------------------------------------------------

def relaunch_phase2() -> None:
    sel = choose_run('RELANZAR FASE 2 DE UN ESTUDIO')
    if not sel:
        return
    run_dir, ids, species = sel['dir'], sel['ids'], sel['species']
    if len(ids) < 2 or len(species) != 1:
        print('ERROR: la Fase 2 requiere al menos 2 muestras de una sola especie.')
        return
    if sel['done'] != len(ids):
        print(f'AVISO: la Fase 1 del estudio está incompleta ({sel["done"]}/{len(ids)}). '
              'Al reanudar, Nextflow también ejecutará las muestras que falten.')
    resolved = resolve_session_ont(run_dir)
    if resolved is None:
        return
    session, ont = resolved
    print(f'Sesión: {session} | ONT: {ont}')
    params = get_phase2_params(read_run_info(run_dir))
    if params is None:
        return
    reference, gatk, gatk_jar, clair3, clair3_model = params
    if not ask_yes_no('¿Relanzar la Fase 2 reutilizando la Fase 1?' + _auto_note(),
                      default_yes=True):
        print('Cancelado.')
        return
    if not nextflow_available():
        return
    write_run_info(run_dir, session=session, ont_generation=ont,
                   phase2_params={'fixed_reference': reference, 'gatk': gatk, 'gatk_jar': gatk_jar,
                                  'clair3': clair3, 'clair3_model': clair3_model})
    cmd = build_cmd(run_dir / 'samplesheet.tsv', run_dir / 'outputs', ont, True,
                    reference, gatk, gatk_jar, clair3, clair3_model, resume=session)
    print(f'\nReanudando. Resultados: {run_dir}\n')
    returncode = launch_nextflow(cmd, run_dir)
    generate_reports(run_dir, ids, True, returncode)


# ---------------------------------------------------------------------------
# Abrir informes HTML
# ---------------------------------------------------------------------------

REPORT_ORDER = {'phase1': 0, 'phase2': 1, 'final': 2}


def open_in_browser(path: Path) -> None:
    """Abre un HTML con el navegador por defecto sin bloquear el menú."""
    try:
        if shutil.which('xdg-open'):
            subprocess.Popen(['xdg-open', str(path)], stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL, start_new_session=True)
        else:
            webbrowser.open(path.as_uri())
        print(f'  Abriendo: {path.name}')
    except Exception as exc:  # noqa: BLE001
        print(f'  No se pudo abrir {path.name}: {exc}')


def open_reports() -> None:
    studies = sorted((d for d in OUTPUT_ROOT.iterdir()
                      if d.is_dir() and any((d / 'reports').glob('*.html'))),
                     key=run_created, reverse=True) if OUTPUT_ROOT.is_dir() else []
    if not studies:
        print('No hay estudios con informes HTML todavía.')
        return
    print('\n=== ABRIR INFORMES ===')
    n = ask_choice('Estudio (el más reciente primero):',
                   [d.name for d in studies] + ['Volver'], default=None, timed=False)
    if n == len(studies) + 1:
        return
    study = studies[n - 1]
    reports = sorted((study / 'reports').glob('*.html'),
                     key=lambda p: (REPORT_ORDER.get(p.stem.rsplit('_', 1)[-1], 99), p.name))
    labels = [f"{p.stem.rsplit('_', 1)[-1]}  ({p.name})" for p in reports]
    while True:
        print(f'\nInformes de {study.name}:')
        k = ask_choice('Qué abrir:', labels + ['Todos', 'Volver'], default=None, timed=False)
        if k == len(reports) + 2:
            return
        for p in (reports if k == len(reports) + 1 else [reports[k - 1]]):
            open_in_browser(p)


def regenerate_reports() -> None:
    """Rehace los informes HTML con los resultados ya existentes (no ejecuta análisis)."""
    sel = choose_run('REGENERAR INFORMES DE UN ESTUDIO')
    if not sel:
        return
    run_dir, ids = sel['dir'], set(sel['ids'])
    has_snp = (run_dir / 'outputs' / 'phase2' / 'core_snp').is_dir()
    print('Regenerando informes con los resultados existentes (no se ejecuta ningún análisis)...')
    generate_reports(run_dir, ids, has_snp, 0)


# ---------------------------------------------------------------------------

def main() -> None:
    while True:
        print('\n======================================')
        print(' CLONAL WGS — NEXTFLOW (INDEPENDIENTE)')
        print('======================================')
        if TIMEOUT:
            print(f'Si una pregunta (salvo elegir FASTQ o estudio) no se contesta en {_fmt_timeout()}, '
                  'se usa el valor [por defecto].')
        choice = ask_choice('Menú principal:', [
            'Nuevo estudio (pipeline completo)',
            'Añadir muestras a un estudio existente',
            'Relanzar Fase 2 de un estudio',
            'Abrir informes de un estudio',
            'Regenerar informes de un estudio (sin ejecutar análisis)',
            'Salir',
        ], default=None, timed=False)
        if choice == 1:
            run_pipeline()
        elif choice == 2:
            add_samples()
        elif choice == 3:
            relaunch_phase2()
        elif choice == 4:
            open_reports()
        elif choice == 5:
            regenerate_reports()
        else:
            return


if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print('\nCancelado por el usuario.')
        sys.exit(130)
    except EOFError:
        print('\nEntrada cerrada: cancelado.')
        sys.exit(1)
