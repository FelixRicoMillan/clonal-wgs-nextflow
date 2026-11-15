# clonal-wgs-nextflow

> **🚧 Under active development**
>
> This project is currently under development and validation. Features, workflows, and analytical methods may change. It is not yet intended for routine clinical or diagnostic use.

A Nextflow-based workflow for bacterial whole-genome sequencing (WGS) characterization and clonality analysis using Oxford Nanopore Technologies (ONT) reads.

The project is designed to organize reproducible analyses of bacterial isolates, from sequencing inputs through isolate characterization and, when enabled, downstream comparative analysis. It includes a command-line menu, Nextflow modules, analysis scripts, and configurable execution profiles.

> **Scope:** This README describes the interfaces and behavior documented in the current project README. The exact methods, thresholds, reference requirements, and interpretation of clonality results should be checked against the corresponding scripts and configuration before clinical or production use.

## Workflow at a glance

The repository contains Nextflow modules for preprocessing/taxonomic analysis (`modules/local/preprocess_taxonomy.nf`), isolate characterization (`modules/local/characterize.nf`), and a second analysis phase (`modules/local/phase2.nf`). The second phase can be disabled to run only phase 1 and characterization.

Input studies can be prepared interactively using `nextflow_menu.py`, which requests FASTQ files and species, creates a study-specific `samplesheet.tsv` under `results/nextflow_runs/<study>/`, and starts Nextflow with the selected execution profile.

## Requirements

- A Linux environment with Nextflow and the workflow's required software dependencies installed.
- Conda environment(s) configured for the project. The documented interactive entry point uses the `microbioma` environment.
- ONT sequencing FASTQ files and any reference databases required by the selected analysis.

The environment specifications are provided in `environment-bacterial-wgs.yml` and `environment-microbioma.yml`. Check the project's configuration and database paths before starting an analysis; large reference databases are not included in the repository.

## Quick start: interactive menu (daytime and overnight profiles)

Use the `trabajo` profile during the day when the computer is also needed for other tasks, and `completo` overnight or when the machine is idle. Profile selection is manual; the workflow does not automatically switch profiles based on the time of day.

```bash
conda activate microbioma

# Daytime: lower resource usage
python nextflow_menu.py

# Overnight / idle computer: higher resource usage
CLONAL_PROFILE=completo python nextflow_menu.py
```

## Run from an existing samplesheet

`examples/samplesheet_fastq.tsv` is a template only; its example paths do not point to actual data.

```bash
./run.sh trabajo --samplesheet /path/to/my_samplesheet.tsv
```

The `run.sh` wrapper uses Nextflow's `-resume` option to reuse completed tasks where possible.

## Test the workflow without real sequencing data

A Nextflow stub run can check workflow orchestration without carrying out the actual analysis:

```bash
mkdir -p /tmp/prueba && cd /tmp/prueba
touch A.fastq.gz B.fastq.gz
printf 'sample\tspecies\tfastq\tassembly\nA\tEscherichia coli\t/tmp/prueba/A.fastq.gz\t\nB\tEscherichia coli\t/tmp/prueba/B.fastq.gz\t\n' > sheet.tsv
cd -   # return to the project directory
./run.sh trabajo --samplesheet /tmp/prueba/sheet.tsv --outdir /tmp/prueba/out -stub-run
```

A successful stub run does **not** validate biological results or the availability of every external dependency.

## Running on limited hardware: daytime and overnight profiles

The pipeline implements two **manually selected** resource profiles in `nextflow.config` (`profiles.trabajo` and `profiles.completo`). They were configured for a development laptop with **8 logical CPU threads and approximately 11 GiB of usable RAM**. The aim is to allow analyses to run while the computer remains usable during the day, or to allocate more resources when it is otherwise idle.

| Configuration | `trabajo` — daytime / shared computer | `completo` — overnight / idle computer |
|---|---|---|
| Nextflow local executor CPUs | 5 | 7 |
| Nextflow local executor memory | 6 GB | 10 GB |
| Per-task resource limits | 5 CPUs, 6 GB | 7 CPUs, 10 GB |
| Per-task time limit | 72 hours | 72 hours |
| Kraken2 memory mapping | Enabled (avoids loading the entire database into RAM) | Disabled |
| Process scheduling priority | `nice -n 19` and `ionice -c3` (if available) | Normal |

Choose the profile when launching a run:

```bash
# Interactive menu: daytime profile is the default
python nextflow_menu.py

# Interactive menu: overnight / idle-machine profile
CLONAL_PROFILE=completo python nextflow_menu.py

# Direct launch using an existing samplesheet
./run.sh trabajo --samplesheet /path/to/my_samplesheet.tsv
./run.sh completo --samplesheet /path/to/my_samplesheet.tsv
```

The interactive menu selects the profile through `CLONAL_PROFILE` in `nextflow_menu.py`; `run.sh` passes the chosen profile to Nextflow. Both launchers apply reduced CPU/I/O scheduling priority for `trabajo`. **There is no automatic day/night scheduler or automatic profile switching.**

In `nextflow.config`, `executor.cpus`, `executor.memory`, and `process.resourceLimits` define scheduling budgets and per-task resource requests/limits. They **do not constitute a strict operating-system-wide memory cap**. Real memory usage depends on the tools and input data. For exit statuses 137, 139, or 140, the workflow is configured to retry up to two times with increased memory requests, capped by the selected profile's `process.resourceLimits`. These exit statuses do not, by themselves, establish that an out-of-memory condition occurred.

## Useful options

- `--threads N`: set the requested thread count per process; the selected profile already provides a default.
- `--publish_clean_fastq true`: copy cleaned FASTQ files into `results/` (disabled by default to save disk space).
- `--run_phase2 false`: run phase 1 and characterization only.

## Execution reports

The documented run outputs include the following files under `results/`:

- `pipeline_trace.tsv`
- `pipeline_timeline.html`
- `pipeline_execution.html`

These reports help inspect task execution, performance, and resource usage.

## Repository organization

- `main.nf`, `nextflow.config`: main workflow and Nextflow configuration.
- `modules/`: Nextflow process modules.
- `bin/`, `nextflow_scripts/`: supporting analysis and workflow scripts.
- `config/`: configuration files, including database settings.
- `examples/`: input templates.
- `docs/`: supporting documentation.
- `run.sh`, `nextflow_menu.py`: execution entry points.

Large sequencing datasets, local databases, execution results, and Nextflow working directories are intentionally excluded from Git tracking. Local historical code under `_legacy/` is also excluded.
