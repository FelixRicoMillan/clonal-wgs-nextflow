#!/usr/bin/env python3
"""Annotate counted SNPs for species-configured ONT artefact sensitivity.

Species-specific motifs are loaded from species.registry. Motif-context results
are descriptive/sensitivity annotations only and are never evidence of
methylation by themselves. FASTQ cannot prove methylation; raw signal or
modified-base MM/ML evidence is required for that.

The primary SNP distance is never modified by this script.
"""
import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from species.registry import get_species_config


def fasta(path):
    d, n, s = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if n:
                    d[n] = "".join(s).upper()
                n, s = line[1:].split()[0], []
            else:
                s.append(line.strip())
    if n:
        d[n] = "".join(s).upper()
    return d


def as_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


p = argparse.ArgumentParser()
p.add_argument("details_tsv")
p.add_argument("reference_fasta")
p.add_argument("output_tsv")
p.add_argument("--homopolymer-len", type=int, default=7)
p.add_argument("--species", required=True)
a = p.parse_args()

ref = fasta(a.reference_fasta)
cfg = get_species_config(a.species)
motifs = cfg.get("ont_artifacts", {}).get("motifs", [])
compiled = [(m["name"], re.compile(m["pattern"]), bool(m.get("methylation_related", False)))
            for m in motifs]

stats = defaultdict(lambda: {
    "n": 0, "af_sum": 0.0, "af_n": 0,
    "af_bins": Counter(), "subs": Counter()
})
homopolymer_n = 0

with open(a.details_tsv) as fi, open(a.output_tsv, "w", newline="") as fo:
    r = csv.DictReader(fi, delimiter="\t")
    motif_fields = [f"motif_{name.lower()}_context" for name, _, _ in compiled]
    fields = r.fieldnames + motif_fields + [
        "species_specific_motif_context",
        "methylation_motif_context",
        "homopolymer_context",
        "context_11bp",
    ]
    w = csv.DictWriter(fo, fields, delimiter="\t")
    w.writeheader()

    for x in r:
        seq = ref.get(x["chrom"], "")
        pos = int(x["pos"]) - 1
        lo, hi = max(0, pos - 5), min(len(seq), pos + 6)
        ctx = seq[lo:hi]
        motif_window = ctx

        hits = {}
        methylation_hit = False
        for name, rx, methylation_related in compiled:
            hit = bool(rx.search(motif_window))
            hits[name] = hit
            methylation_hit = methylation_hit or (hit and methylation_related)

        hp_window = seq[
            max(0, pos - a.homopolymer_len):
            min(len(seq), pos + a.homopolymer_len + 1)
        ]
        hp = any(b * a.homopolymer_len in hp_window for b in "ACGT")

        for name, _, _ in compiled:
            x[f"motif_{name.lower()}_context"] = str(hits[name])
        x.update(
            species_specific_motif_context=str(any(hits.values())),
            methylation_motif_context=str(methylation_hit),
            homopolymer_context=str(hp),
            context_11bp=ctx,
        )
        w.writerow(x)

        hit_names = [name for name, _, _ in compiled if hits[name]]
        group = "_and_".join(hit_names) if hit_names else (
            "Outside_species_specific_motifs" if compiled
            else "No_species_specific_motif"
        )
        st = stats[group]
        st["n"] += 1
        homopolymer_n += int(hp)

        af = as_float(x.get("af_a"))
        if af is None:
            af = as_float(x.get("af_b"))
        if af is not None:
            st["af_sum"] += af
            st["af_n"] += 1
            if af < 0.85:
                st["af_bins"]["0.80-<0.85"] += 1
            elif af < 0.90:
                st["af_bins"]["0.85-<0.90"] += 1
            elif af < 0.95:
                st["af_bins"]["0.90-<0.95"] += 1
            else:
                st["af_bins"][">=0.95"] += 1

        ref_base = x.get("ref", "")
        aa, ab = x.get("allele_a", ""), x.get("allele_b", "")
        if aa == ref_base and ab != ref_base:
            alt = ab
        elif ab == ref_base and aa != ref_base:
            alt = aa
        else:
            alt = "?"
        st["subs"][f"{ref_base}>{alt}"] += 1

summary_path = Path(a.output_tsv)
if summary_path.name.endswith(".snp_artifacts.tsv"):
    summary_path = summary_path.with_name(
        summary_path.name.replace(".snp_artifacts.tsv", ".snp_artifacts.summary.tsv")
    )
else:
    summary_path = summary_path.with_suffix(summary_path.suffix + ".summary.tsv")

groups = list(stats)
if not groups:
    groups = ["No_species_specific_motif"]
total = sum(stats[g]["n"] for g in groups)

with open(summary_path, "w", newline="") as fo:
    fields = [
        "group", "snp_count", "pct_total", "af_mean",
        "af_0.80_lt_0.85", "af_0.85_lt_0.90",
        "af_0.90_lt_0.95", "af_ge_0.95",
        "substitution_spectrum", "homopolymer_total_all_snps",
    ]
    w = csv.DictWriter(fo, fields, delimiter="\t")
    w.writeheader()
    for group in groups:
        st = stats[group]
        w.writerow({
            "group": group,
            "snp_count": st["n"],
            "pct_total": f"{(100.0 * st['n'] / total) if total else 0:.2f}",
            "af_mean": f"{(st['af_sum'] / st['af_n']) if st['af_n'] else 0:.4f}",
            "af_0.80_lt_0.85": st["af_bins"]["0.80-<0.85"],
            "af_0.85_lt_0.90": st["af_bins"]["0.85-<0.90"],
            "af_0.90_lt_0.95": st["af_bins"]["0.90-<0.95"],
            "af_ge_0.95": st["af_bins"][">=0.95"],
            "substitution_spectrum": "; ".join(
                f"{k}:{v}" for k, v in sorted(st["subs"].items())
            ),
            "homopolymer_total_all_snps": homopolymer_n,
        })
