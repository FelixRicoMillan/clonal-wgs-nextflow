#!/usr/bin/env python3
"""Optional bacterial isolate characterization from ONT reads/assembly.

The clonality analysis does not depend on this module. When the corresponding
programs/databases are installed, it can assemble ONT reads with Flye and run
MLST, spaTyper (S. aureus), AMRFinderPlus, ECTyper (E. coli),
Kleborate (Klebsiella), and ABRicate
screens for VFDB and PlasmidFinder. Missing tools are reported explicitly and
do not abort the core SNP pipeline.
"""
import argparse, csv, os, re, shutil, subprocess
import shlex
from pathlib import Path

from pipeline_config import CONFIG, get as cfg_get, path as cfg_path
from species.registry import get_species_config

CHARACTERIZATION_ENV = os.environ.get("CHARACTERIZATION_ENV", "bacterial-wgs")
ONT_ENV = os.environ.get("ONT_ENV", "microbioma")
CONDA_EXE = os.environ.get("CONDA_EXE", "")
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# MLST scheme selection is resolved dynamically from the species map bundled
# with the installed tseemann/mlst package. This allows one species to have
# multiple legitimate schemes without maintaining a hard-coded species table.


def run(cmd, cwd=None):
    try:
        return subprocess.run(cmd, text=True, capture_output=True, check=False, cwd=cwd)
    except Exception as e:
        return None


def env_cmd(tool, *args):
    return ["mamba", "run", "-n", CHARACTERIZATION_ENV, tool, *map(str, args)]


def env_has(tool):
    if not shutil.which("mamba"):
        return False
    r = run(["mamba", "run", "-n", CHARACTERIZATION_ENV, "which", tool])
    return bool(r and r.returncode == 0 and (r.stdout or "").strip())


def conda_cmd(env, tool, *args):
    """Run a tool in an explicit Conda environment; never depend on current PATH."""
    runner = CONDA_EXE if CONDA_EXE and os.path.exists(CONDA_EXE) else (shutil.which("conda") or shutil.which("mamba"))
    if not runner:
        return None
    return [runner, "run", "--no-capture-output", "-n", env, tool, *map(str, args)]


def conda_has(env, tool):
    cmd = conda_cmd(env, "bash", "-lc", f"command -v {shlex.quote(tool)}")
    if not cmd:
        return False
    r = run(cmd)
    return bool(r and r.returncode == 0 and (r.stdout or "").strip())


def run_in_env(env, tool, *args, cwd=None):
    cmd = conda_cmd(env, tool, *args)
    return run(cmd, cwd=cwd) if cmd else None


def krocus_db_for_species(species):
    """Return a Krocus allele directory explicitly validated in databases.yaml."""
    norm = " ".join((species or "").split()).lower()
    key_by_species = {
        "escherichia coli": "escherichia_coli",
        "staphylococcus aureus": "staphylococcus_aureus",
    }
    key = key_by_species.get(norm)
    if not key:
        return None
    entry = cfg_get("krocus", "databases", key, default={}) or {}
    if not entry.get("validated", False):
        return None
    rel = entry.get("path")
    if not rel:
        return None
    p = cfg_path("krocus", "databases", key, "path")
    return p if p and p.is_dir() and any(p.iterdir()) else None

def mlst_species_map_path():
    """Return the project-bundled MLST species/scheme map."""
    p = cfg_path("mlst", "species_map", required=False)
    return str(p) if p and p.is_file() else None

def mlst_schemes_for_species(species):
    """Return every MLST scheme applicable to the identified bacterium.

    The mapping comes directly from scheme_species_map.tab bundled with the
    installed mlst database. Exact genus+species matches are preferred.
    If none exist, genus-level entries (blank SPECIES column) are used.

    This deliberately avoids unrestricted mlst auto-detection, preventing an
    assembly from being assigned to an unrelated bacterial genus merely
    because that scheme happens to produce the best partial allele matches.
    """
    species = " ".join((species or "").split())
    parts = species.split()
    if len(parts) < 2:
        return [], "invalid_species"

    genus, epithet = parts[0], parts[1]
    map_path = mlst_species_map_path()
    if not map_path:
        return [], "species_map_not_found"

    # Read the mapping file from inside bacterial-wgs. We do not depend on
    # `mlst --list`: the map itself defines the schemes available to mlst.
    try:
        map_text = Path(map_path).read_text(errors="replace")
    except OSError:
        return [], "species_map_unreadable"

    exact = []
    genus_level = []

    for raw in map_text.splitlines():
        raw = raw.strip()
        if not raw or raw.startswith("#"):
            continue

        # Preserve an empty third column: it denotes a genus-level scheme.
        cols = raw.split("	")
        if len(cols) < 2:
            cols = raw.split(None, 2)
        if len(cols) < 2:
            continue

        scheme = cols[0].strip()
        map_genus = cols[1].strip()
        map_species = cols[2].strip() if len(cols) >= 3 else ""

        if map_genus.casefold() != genus.casefold():
            continue

        if map_species:
            if map_species.casefold() == epithet.casefold():
                exact.append(scheme)
        else:
            genus_level.append(scheme)

    # If the database contains species-specific schemes, those are the most
    # appropriate ones. Otherwise use every genus-level scheme. Deduplicate
    # while retaining the order in the mlst mapping file.
    selected = exact if exact else genus_level
    schemes = list(dict.fromkeys(selected))

    if exact:
        mode = "species_exact"
    elif genus_level:
        mode = "genus_fallback"
    else:
        mode = "no_mapping"

    return schemes, mode



def compact(r, limit=12000):
    """Compact captured stdout/stderr for TSV/report fields."""
    if r is None:
        return ""
    txt = (r.stdout or "") + (("\n" + r.stderr) if r.stderr else "")
    return txt.strip().replace("\r", "").replace("\n", " | ")[:limit]


def top_species(report):
    best=(0.0,"NA")
    if not report or not os.path.exists(report): return best[1],best[0]
    with open(report) as f:
        for ln in f:
            x=ln.rstrip().split("\t")
            if len(x)>=6 and x[3]=="S":
                try: pct=float(x[0].strip())
                except ValueError: continue
                if pct>best[0]: best=(pct,x[5].strip())
    return best[1],best[0]


def add(rows, key, status, result=""):
    rows += [(key+"_status", status), (key+"_result", result)]


def characterize_spa(sample, assembly, rows, work):
    """CGE spaTyper for S. aureus; reuse an existing valid result when possible."""
    script = PROJECT_ROOT / "tools" / "spatyper" / "spatyper.py"
    database = PROJECT_ROOT / "config" / "spatyper_db"
    required = ("spa_sequences.fna", "spa_repeats.fna", "spa_repeats.tab", "spa_types.txt")
    # Previous manual validation stored results alongside the sample directory.
    previous = work.parent / "spa_typing" / "spaType_results.tsv"
    destination = work / "spa_typing"
    result_file = destination / "spaType_results.tsv"
    rows.append(("spa_output", str(result_file)))

    if not script.is_file():
        add(rows, "spa", "TOOL_NOT_FOUND", str(script))
        return
    if not all((database / name).is_file() and (database / name).stat().st_size for name in required):
        add(rows, "spa", "DB_NOT_FOUND", str(database))
        return

    def parse_result(path):
        if not path.is_file():
            return None
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) >= 5 and re.fullmatch(r"t\d+", cols[0].strip()):
                return cols[:5]
        return None

    result = parse_result(result_file)
    source = result_file
    if result is None:
        result = parse_result(previous)
        source = previous
    if result is None:
        if not shutil.which("blastn") or not shutil.which("makeblastdb"):
            add(rows, "spa", "TOOL_NOT_FOUND", "BLAST+ (blastn/makeblastdb)")
            return
        destination.mkdir(parents=True, exist_ok=True)
        # CGE spaTyper requires a trailing separator on its -db argument.
        cmd = ["python", str(script), "-i", str(assembly.resolve()),
               "-db", str(database) + os.sep, "-o", str(destination.resolve())]
        r = run(cmd, cwd=destination)
        result = parse_result(result_file) if r and r.returncode == 0 else None
        source = result_file
        if result is None:
            add(rows, "spa", "FAILED", compact(r) or "No valid spa type assigned")
            return

    spa_type, repeats, contig, position, orientation = result
    add(rows, "spa", "OK", spa_type)
    rows.extend((("spa_type", spa_type), ("spa_repeats", repeats),
                 ("spa_contig", contig), ("spa_position", position),
                 ("spa_orientation", orientation), ("spa_result_file", str(source))))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--kraken-report")
    p.add_argument("--species", help="Expected isolate species (e.g. MALDI-TOF); falls back to Kraken")
    p.add_argument("--reads", help="ONT FASTQ(.gz), used for optional Flye assembly")
    p.add_argument("--assembly", help="Existing assembly; preferred over --reads")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--ont-generation", choices=("modern","legacy"), default="modern", help="Controls assembler only: modern=Flye; legacy=Canu")
    p.add_argument("--typing-mode", choices=("auto","assembly","krocus"), default="auto", help="auto=Krocus when a verified species DB exists, otherwise assembly MLST")
    a=p.parse_args()

    kraken_sp,pct=top_species(a.kraken_report)
    sp=(a.species or kraken_sp).strip()
    try:
        species_cfg = get_species_config(sp)
    except ValueError as e:
        raise SystemExit(f"ERROR: {e}")
    rows=[("sample",a.sample),("expected_species",sp),("kraken_species",kraken_sp),("kraken_pct",f"{pct:.3f}"),("ont_generation",a.ont_generation),("ont_env",ONT_ENV),("characterization_env",CHARACTERIZATION_ENV),("database_config","config/databases.yaml")]
    out=Path(a.out); work=out.parent / f"{a.sample}.characterization"
    work.mkdir(parents=True, exist_ok=True)

    assembly = Path(a.assembly) if a.assembly and Path(a.assembly).exists() else None
    if assembly:
        add(rows, "assembly", "PROVIDED", str(assembly))
        rows.append(("assembler", "provided"))
    elif a.reads and Path(a.reads).exists():
        if a.ont_generation == "legacy":
            rows.append(("assembler", "canu"))
            if conda_has(ONT_ENV, "canu"):
                canu_dir = work / "canu"
                asm = canu_dir / f"{a.sample}.contigs.fasta"
                if not asm.exists():
                    canu_dir.mkdir(parents=True, exist_ok=True)
                    genome_size = os.environ.get("CANU_GENOME_SIZE", "5m")
                    r = run_in_env(
                        ONT_ENV, "canu",
                        "-p", a.sample, "-d", str(canu_dir),
                        f"genomeSize={genome_size}", "useGrid=false",
                        f"maxThreads={a.threads}", "-nanopore", a.reads
                    )
                else:
                    r = None
                if asm.exists():
                    assembly = asm
                    add(rows, "assembly", "OK", str(asm))
                else:
                    add(rows, "assembly", "FAILED", compact(r))
            else:
                add(rows, "assembly", "TOOL_NOT_FOUND", f"{ONT_ENV}: canu")
        else:
            rows.append(("assembler", "flye"))
            if conda_has(ONT_ENV, "flye"):
                flye_dir = work / "flye"
                asm = flye_dir / "assembly.fasta"
                if not asm.exists():
                    flye_dir.mkdir(parents=True, exist_ok=True)
                    r = run_in_env(
                        ONT_ENV, "flye", "--nano-hq", a.reads,
                        "--out-dir", str(flye_dir), "--threads", str(a.threads)
                    )
                else:
                    r = None
                if asm.exists():
                    assembly = asm
                    add(rows, "assembly", "OK", str(asm))
                else:
                    add(rows, "assembly", "FAILED", compact(r))
            else:
                add(rows, "assembly", "TOOL_NOT_FOUND", f"{ONT_ENV}: flye")
    else:
        add(rows, "assembly", "NO_ASSEMBLY_OR_READS")

    # Typing strategy is independent of ONT generation. ONT generation chooses
    # the assembler (Canu/Flye); typing mode chooses Krocus vs assembly MLST.
    kdb = krocus_db_for_species(sp) if species_cfg["typing"]["allow_krocus"] else None
    if a.typing_mode == "krocus" and not species_cfg["typing"]["allow_krocus"]:
        use_krocus = False
    else:
        use_krocus = (a.typing_mode == "krocus") or (
            a.typing_mode == "auto" and
            species_cfg["typing"]["preferred_mode"] == "auto" and
            kdb is not None
        )
    rows.append(("typing_requested", a.typing_mode))
    rows.append(("krocus_verified_db", str(kdb) if kdb else "none"))

    if use_krocus and kdb:
        rows.append(("mlst_primary_method", "krocus_reads"))
        if not a.reads or not Path(a.reads).exists():
            add(rows, "krocus", "NO_READS")
        elif not conda_has(ONT_ENV, "krocus"):
            add(rows, "krocus", "TOOL_NOT_FOUND", f"{ONT_ENV}: krocus")
        else:
            kout = work / f"{a.sample}.krocus.tsv"
            r = run_in_env(
                ONT_ENV, "krocus", str(kdb), a.reads,
                "--kmer", "15", "--min_block_size", "300", "--margin", "500",
                "--output_file", str(kout)
            )
            final_line = ""
            if kout.exists():
                for line in reversed(kout.read_text(errors="replace").splitlines()):
                    if line.strip():
                        final_line = line.strip()
                        break
            ok = bool(r and r.returncode == 0 and kout.exists() and final_line)
            add(rows, "krocus", "OK" if ok else "FAILED",
                final_line if final_line else compact(r))
            if ok:
                parts = final_line.split("\t")
                st = parts[0].strip() if parts else ""
                score = parts[1].strip() if len(parts) > 1 else ""
                profile = "\t".join(x.strip() for x in parts[2:] if x.strip())
                rows.append(("krocus_final_st", st))
                rows.append(("krocus_final_score", score))
                rows.append(("krocus_final_profile", profile))
                rows.append(("krocus_has_nonexact_alleles", "yes" if "*" in profile else "no"))
                rows.append(("krocus_full_result", str(kout)))
    elif a.typing_mode == "krocus" and not kdb:
        # Explicit Krocus request cannot silently become another primary method.
        rows.append(("mlst_primary_method", "krocus_unavailable"))
        reason = (
            f"Krocus is not enabled by the species module for {sp}"
            if not species_cfg["typing"]["allow_krocus"]
            else f"No verified Krocus DB configured for {sp}"
        )
        add(rows, "krocus", "DB_NOT_FOUND", reason)
    else:
        rows.append(("mlst_primary_method", "mlst_assembly"))
        if kdb:
            add(rows, "krocus", "NOT_SELECTED", "Assembly MLST explicitly selected")
        else:
            add(rows, "krocus", "DB_NOT_FOUND", f"No verified Krocus DB configured for {sp}; assembly MLST selected")

    if not assembly:
        for key in ("mlst","amrfinderplus","ectyper","kleborate","abricate_vfdb","abricate_plasmidfinder"):
            add(rows,key,"NO_ASSEMBLY")
        add(rows, "spa", "NO_ASSEMBLY" if sp.casefold() == "staphylococcus aureus" else "NOT_APPLICABLE")
    else:
        if sp.casefold() == "staphylococcus aureus":
            characterize_spa(a.sample, assembly, rows, work)
        else:
            add(rows, "spa", "NOT_APPLICABLE")

        # Species-aware MLST. Resolve ALL schemes belonging to the identified
        # species from mlst's own bundled scheme_species_map.tab, then run each
        # independently. Never use unrestricted cross-species auto-detection.
        if env_has("mlst"):
            mlst_schemes, mapping_mode = mlst_schemes_for_species(sp)
            # Resolve only species-aware candidate schemes. Do not depend on
            # parsing `mlst --list`, whose diagnostics/list can be split across streams.
            mapped_schemes = list(mlst_schemes)
            runnable_schemes = []
            for candidate in mapped_schemes:
                probe = run(env_cmd("mlst", "--full", "--scheme", candidate, str(assembly)))
                if probe and probe.returncode == 0:
                    runnable_schemes.append(candidate)
            mlst_schemes = runnable_schemes

            # Conservative species-aware alias: when the mapped identifier is not
            # runnable, probe exactly the identified genus (verified for
            # K. pneumoniae: kpneumoniae -> klebsiella). Never run unrestricted MLST.
            if mapped_schemes and not mlst_schemes:
                genus_scheme = sp.split()[0].casefold() if sp.split() else ""
                if genus_scheme:
                    probe = run(env_cmd("mlst", "--full", "--scheme", genus_scheme, str(assembly)))
                    if probe and probe.returncode == 0:
                        mlst_schemes = [genus_scheme]
                        mapping_mode = mapping_mode + "+genus_scheme_alias"
                    else:
                        mapping_mode = mapping_mode + "+runnable_filter"
            else:
                mapping_mode = mapping_mode + "+runnable_filter"
            rows.append(("mlst_mapping_mode", mapping_mode))
            rows.append(("mlst_schemes", ",".join(mlst_schemes)))
            if mlst_schemes:
                scheme_results = []
                scheme_statuses = []
                for mlst_scheme in mlst_schemes:
                    r = run(env_cmd("mlst","--full","--scheme",mlst_scheme,str(assembly)))
                    status = "OK" if r and r.returncode == 0 else "FAILED"
                    result = compact(r)
                    scheme_statuses.append(status)
                    scheme_results.append(f"[{mlst_scheme}] {result}")
                    add(rows, f"mlst_{mlst_scheme}", status, result)
                overall = "OK" if all(s == "OK" for s in scheme_statuses) else "PARTIAL"
                add(rows, "mlst", overall, " || ".join(scheme_results))
            else:
                add(rows, "mlst", "NO_SPECIES_SCHEME",
                    f"No installed MLST scheme mapped to species: {sp} ({mapping_mode})")
        else:
            add(rows,"mlst","TOOL_NOT_FOUND",f"{CHARACTERIZATION_ENV}: mlst")

        # Species-aware AMR / resistance-associated genes and mutations.
        # Preserve AMRFinderPlus' native tabular output as a standalone TSV.
        amr=shutil.which("amrfinder") or shutil.which("amrfinderplus")
        if amr:
            amr_db = cfg_path("amrfinderplus", "database")
            amr_dir = work / "amrfinder"
            amr_dir.mkdir(parents=True, exist_ok=True)
            amr_out = amr_dir / "output.tsv"
            amr_cmd = [amr, "--database", str(amr_db), "-n", str(assembly)]
            amr_organism = species_cfg.get("amrfinder_organism")
            if amr_organism:
                amr_cmd += ["--organism", amr_organism]
            r=run(amr_cmd)
            if r and r.returncode == 0:
                amr_out.write_text(r.stdout or "", encoding="utf-8")
            rows.append(("amrfinder_organism", amr_organism or "none"))
            rows.append(("amrfinderplus_output", str(amr_out)))
            add(rows,"amrfinderplus","OK" if r and r.returncode==0 else "FAILED",compact(r))
        else: add(rows,"amrfinderplus","TOOL_NOT_FOUND")

        # Species-aware typing.
        if species_cfg["ectyper"]:
            if env_has("ectyper"):
                edir=work/"ectyper"; edir.mkdir(exist_ok=True)
                ectyper_db = cfg_path("ectyper", "antigen_database", required=False) or cfg_path("ectyper", "database_root", required=False)
                eargs = ["ectyper", "-i", str(assembly), "-o", str(edir), "--pathotype"]
                if ectyper_db:
                    eargs += ["--dbpath", str(ectyper_db)]
                r=run(env_cmd(*eargs))
                add(rows,"ectyper","OK" if r and r.returncode==0 else "FAILED",compact(r))
            else: add(rows,"ectyper","TOOL_NOT_FOUND",f"{CHARACTERIZATION_ENV}: ectyper")
        else: add(rows,"ectyper","NOT_APPLICABLE")

        if species_cfg["kleborate"]:
            if env_has("kleborate"):
                kdir = work / "kleborate"
                # Kleborate v3 requires an output directory. Remove only this
                # module's previous output so a re-run cannot silently reuse
                # stale results; the rest of the characterization is untouched.
                if kdir.exists():
                    shutil.rmtree(kdir)
                kdir.mkdir(parents=True, exist_ok=True)

                kargs = ["-a", str(assembly), "-o", str(kdir)]
                # kpsc is the appropriate Kleborate preset for the
                # K. pneumoniae species complex. Other Klebsiella species are
                # left to Kleborate's default/module selection rather than
                # forcing the wrong species-complex preset.
                if species_cfg.get("kleborate_preset"):
                    kargs += ["-p", species_cfg["kleborate_preset"]]

                r = run(env_cmd("kleborate", *kargs))
                generated = sorted(str(p) for p in kdir.rglob("*") if p.is_file())
                result = compact(r)
                if generated:
                    result += (" | " if result else "") + "output_files=" + ",".join(generated)
                add(rows, "kleborate", "OK" if r and r.returncode == 0 else "FAILED", result)
                rows.append(("kleborate_outdir", str(kdir)))
            else: add(rows,"kleborate","TOOL_NOT_FOUND",f"{CHARACTERIZATION_ENV}: kleborate")
        else: add(rows,"kleborate","NOT_APPLICABLE")

        # Virulence and plasmid replicons via ABRicate, using the project-local DB snapshot.
        if env_has("abricate"):
            abricate_db = cfg_path("abricate", "database_root")
            dbs=run(env_cmd("abricate","--datadir",str(abricate_db),"--list"))
            dbtxt=(dbs.stdout.lower() if dbs else "")
            for db,key in (("vfdb","abricate_vfdb"),("plasmidfinder","abricate_plasmidfinder")):
                if db in dbtxt:
                    r=run(env_cmd("abricate","--datadir",str(abricate_db),"--db",db,str(assembly)))
                    add(rows,key,"OK" if r and r.returncode==0 else "FAILED",compact(r))
                else: add(rows,key,"DB_NOT_FOUND",db)
        else:
            add(rows,"abricate_vfdb","TOOL_NOT_FOUND",f"{CHARACTERIZATION_ENV}: abricate")
            add(rows,"abricate_plasmidfinder","TOOL_NOT_FOUND",f"{CHARACTERIZATION_ENV}: abricate")

    with open(out,"w",newline="") as f:
        w=csv.writer(f,delimiter="\t"); w.writerow(["field","value"]); w.writerows(rows)

if __name__=="__main__": main()
