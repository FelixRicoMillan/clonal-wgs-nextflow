#!/usr/bin/env python3
"""Discover candidate bacterial references from NCBI Datasets.

v2.3.3 policy
-------------
1. Query NCBI RefSeq *Reference genomes* for the requested taxon.
2. If one or more Reference genomes exist, use ONLY those as candidates.
3. Only when NCBI has no Reference genome for that taxon, fall back to a
   limited set of complete, annotated RefSeq assemblies for group-level QC.

Important: --tax-exact-match is intentionally NOT used. Bacterial reference
assemblies are commonly attached to strain/subspecies descendants of the
species taxon (e.g. E. coli K-12 MG1655 and O157:H7 Sakai). Using exact-match
can therefore hide the very strain-level reference genomes we want to find.

This module does not choose the final reference. identify_species.sh maps all
isolates in the comparison group against every candidate returned here and the
group-level QC modules select one common reference.
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys

ACC_RE = re.compile(r"GCF_\d+\.\d+")


def run_query(species: str, reference_only: bool, limit: int) -> list[str]:
    cmd = [
        "datasets", "summary", "genome", "taxon", species,
        "--assembly-source", "RefSeq",
        "--assembly-level", "complete",
        "--annotated",
        "--exclude-atypical",
        "--exclude-multi-isolate",
        "--mag", "exclude",
        "--limit", str(limit),
        "--report", "ids_only",
        "--as-json-lines",
    ]
    if reference_only:
        cmd.append("--reference")

    proc = subprocess.run(cmd, text=True, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(
            "NCBI Datasets falló:\n  " + " ".join(cmd) + "\n" + proc.stderr.strip()
        )

    seen, out = set(), []
    for acc in ACC_RE.findall(proc.stdout):
        if acc not in seen:
            seen.add(acc)
            out.append(acc)
    return out


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("species")
    p.add_argument("output_tsv")
    p.add_argument("--max-candidates", type=int, default=8,
                   help="máximo usado SOLO para el fallback de genomas completos")
    p.add_argument("--query-limit", type=int, default=50)
    args = p.parse_args()

    if not shutil.which("datasets"):
        print("ERROR: 'datasets' no está en PATH; no se puede consultar NCBI.", file=sys.stderr)
        return 2
    if args.max_candidates < 1:
        p.error("--max-candidates debe ser >=1")

    try:
        # Reference genomes are intentionally not capped by max-candidates:
        # if NCBI designates them as references, all should enter the small
        # group-level comparison set. A generous safety limit avoids an
        # accidental unbounded query while remaining far above normal counts.
        refs = run_query(args.species, True, 100)
    except RuntimeError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 3

    rows = []
    if refs:
        for acc in refs:
            rows.append({
                "accession": acc,
                "chromosome_only": "true",
                "description": "NCBI RefSeq Reference genome",
                "source": "ncbi_reference",
            })
        policy = "reference_only"
        print(f"NCBI: {len(refs)} Reference genome(s) encontrado(s) para {args.species}.")
        print("Política AUTO: se evaluarán SOLO los Reference genomes de NCBI.")
    else:
        print(f"NCBI: no hay Reference genomes para {args.species}.", file=sys.stderr)
        print("AUTO fallback: buscando genomas RefSeq completos y anotados para QC de grupo.", file=sys.stderr)
        try:
            complete = run_query(
                args.species, False, max(args.query_limit, args.max_candidates)
            )
        except RuntimeError as e:
            print(f"ERROR: {e}", file=sys.stderr)
            return 3
        for acc in complete[: args.max_candidates]:
            rows.append({
                "accession": acc,
                "chromosome_only": "true",
                "description": "NCBI RefSeq complete genome (fallback; no Reference genome available)",
                "source": "ncbi_complete_refseq_fallback",
            })
        policy = "complete_refseq_fallback"
        print(f"Fallback: {len(rows)} genoma(s) completo(s) conservado(s) para QC de grupo.")

    with open(args.output_tsv, "w", newline="") as f:
        fields = ["accession", "chromosome_only", "description", "source"]
        w = csv.DictWriter(f, fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    print(f"Candidatas NCBI conservadas: {len(rows)} | política={policy}")
    for i, r in enumerate(rows, 1):
        print(f"  {i}) {r['accession']} [{r['source']}]")
    return 0 if rows else 4


if __name__ == "__main__":
    raise SystemExit(main())
