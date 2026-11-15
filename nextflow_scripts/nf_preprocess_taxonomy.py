#!/usr/bin/env python3
"""Noninteractive FASTQ preprocessing and conservative taxonomic gate for Nextflow."""
import argparse
import csv
import gzip
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))
from pipeline_config import CONFIG, project_path  # noqa: E402


def run(command, stdout=None):
    print("+", " ".join(map(str, command)), flush=True)
    subprocess.run([str(x) for x in command], stdout=stdout, check=True)


def normalize(s):
    return " ".join(str(s).strip().rstrip(".,;:").split()).casefold()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--species", required=True)
    p.add_argument("--reads", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--kraken-memory-mapping", action="store_true",
                   help="Kraken2 --memory-mapping: no carga la base en RAM (mas lento, menos memoria)")
    a = p.parse_args()

    if not a.sample or "/" in a.sample or a.sample in (".", ".."):
        p.error("ID de muestra no válido")
    if a.threads < 1:
        p.error("--threads debe ser >= 1")

    trimmed = Path(f"{a.sample}.trimmed.fastq.gz")
    clean = Path(f"{a.sample}.clean.fastq.gz")
    kraken_report = Path(f"{a.sample}.kraken2.report.txt")
    kraken_output = Path(f"{a.sample}.kraken2.output.txt")
    bracken = Path(f"{a.sample}.bracken.species.tsv")
    bracken_report = Path(f"{a.sample}.bracken.report.txt")
    taxonomy = Path(f"{a.sample}.taxonomy.tsv")
    qc = Path(f"{a.sample}.qc.tsv")

    run(["porechop_abi", "-i", a.reads, "-o", trimmed, "--threads", a.threads])

    # Fail the process if either command in the Filtlong/gzip pipe fails.
    with clean.open("wb") as out:
        filt = subprocess.Popen(["filtlong", "--min_length", "1000",
                                 "--keep_percent", "95", str(trimmed)],
                                stdout=subprocess.PIPE)
        gz = subprocess.Popen(["gzip", "-c"], stdin=filt.stdout, stdout=out)
        filt.stdout.close()
        gz_rc = gz.wait()
        filt_rc = filt.wait()
    if filt_rc or gz_rc:
        clean.unlink(missing_ok=True)
        raise RuntimeError(f"Filtlong/gzip falló: {filt_rc}/{gz_rc}")
    if not clean.stat().st_size:
        raise RuntimeError("FASTQ limpio vacío")

    # Reuse the validated QC script from the legacy pipeline.
    run([sys.executable, str(ROOT / 'bin' / 'qc_reads.py'), clean, qc])

    kraken_db = project_path((CONFIG.get("kraken2") or {})["database"])
    kraken_cmd = ["kraken2", "--db", kraken_db, "--threads", a.threads,
                  "--report", kraken_report, "--output", kraken_output]
    if a.kraken_memory_mapping:
        kraken_cmd.append("--memory-mapping")
    run(kraken_cmd + [clean])
    cfg = CONFIG.get("bracken") or {}
    bracken_db = project_path(cfg.get("database") or (CONFIG.get("kraken2") or {})["database"])
    run(["bracken", "-d", bracken_db, "-i", kraken_report,
         "-o", bracken, "-w", bracken_report,
         "-r", int(cfg.get("read_length", 300)), "-l", "S",
         "-t", int(cfg.get("threshold", 10))])

    best = None
    with bracken.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            try:
                fraction = float(row.get("fraction_total_reads") or 0)
            except ValueError:
                continue
            if best is None or fraction > best[0]:
                best = (fraction, (row.get("name") or "").strip())
    if not best or not best[1]:
        raise RuntimeError("Bracken no identificó una especie")
    expected = normalize(a.species)
    observed = normalize(best[1])
    matched = expected == observed
    with taxonomy.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["sample", "maldi_expected", "bracken_species",
                         "bracken_fraction", "taxonomic_match"])
        writer.writerow([a.sample, a.species, best[1], f"{best[0]:.6f}", matched])
    if not matched:
        raise RuntimeError(f"DISCORDANCIA MALDI/Bracken: {a.species!r} vs {best[1]!r}. "
                           "Proceso detenido; revisar manualmente.")
    print(f"Identificación concordante: {a.species} ({best[0]*100:.2f}%)")


if __name__ == "__main__":
    main()
