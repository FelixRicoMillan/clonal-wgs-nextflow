# Bacterial WGS Characterization and Clonality Analysis

**Oxford Nanopore Technologies | Nextflow DSL2 | Microbial Genomics**

![Nextflow](https://img.shields.io/badge/Nextflow-DSL2-269b69)
![Python](https://img.shields.io/badge/Python-3-3776AB)
![Linux](https://img.shields.io/badge/Platform-Linux-555555)
![ONT](https://img.shields.io/badge/Sequencing-Oxford%20Nanopore-007C91)


> **🚧 Under active development**
>
> This project is currently under development and validation. Features, workflows, and analytical methods may change. It is not yet intended for routine clinical or diagnostic use.

A Nextflow-based workflow for bacterial whole-genome sequencing (WGS) characterization and clonality analysis using Oxford Nanopore Technologies (ONT) reads.

The project is designed to organize reproducible analyses of bacterial isolates, from sequencing inputs through isolate characterization and, when enabled, downstream comparative analysis. It includes a command-line menu, Nextflow modules, analysis scripts, and configurable execution profiles.

> **Scope:** This README describes the interfaces and behavior documented in the current project README. The exact methods, thresholds, reference requirements, and interpretation of clonality results should be checked against the corresponding scripts and configuration before clinical or production use.

## Workflow at a glance

The repository contains Nextflow modules for preprocessing/taxonomic analysis (`modules/local/preprocess_taxonomy.nf`), isolate characterization (`modules/local/characterize.nf`), and a second analysis phase (`modules/local/phase2.nf`). The second phase can be disabled to run only phase 1 and characterization.

Input studies can be prepared interactively using `nextflow_menu.py`, which requests FASTQ files and species, creates a study-specific `samplesheet.tsv` under `results/nextflow_runs/<study>/`, and starts Nextflow with the selected execution profile.

## Workflow architecture

### Input, preprocessing and bacterial characterization

![Preprocessing and characterization](docs/pipeline_schema_en-1.png)

### Core-genome SNP analysis and reporting

![Core-genome SNPs and reports](docs/pipeline_schema_en-2.png)

[View the complete workflow diagram (PDF)](docs/pipeline_schema_en.pdf)

## Requirements

- A Linux environment with Nextflow and the workflow's required software dependencies installed.
- Conda environment(s) configured for the project. The documented interactive entry point uses the `microbioma` environment.
- ONT sequencing FASTQ files and any reference databases required by the selected analysis.

The environment specifications are provided in `environment-bacterial-wgs.yml` and `environment-microbioma.yml`. Check the project's configuration and database paths before starting an analysis; large reference databases are not included in the repository.

## Quick start: interactive menu (daytime and overnight profiles)

Use the `trabajo` profile during the day when the computer is also needed for other tasks, and `completo` overnight or when the machine is idle. Profile selection is manual; the workflow does not automatically switch profiles based on the time of day.

```bash
mamba activate microbioma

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

## Execution profiles: current workstation

The two profiles are **defined** in `nextflow.config` (`profiles.trabajo` and `profiles.completo`) and **selected when launching the pipeline**, without editing the configuration file each time. The current configuration was adjusted for an Ubuntu workstation with **32 logical CPU threads, 64 GB RAM, and two 2 TB NVMe SSDs**. `trabajo` leaves more resources available for interactive work; `completo` is intended for an otherwise idle machine. Neither profile is selected automatically according to the time of day.

| Configuration | `trabajo` — shared workstation | `completo` — idle workstation |
|---|---:|---:|
| Default `params.threads` | 12 | 16 |
| Nextflow local executor CPUs (`executor.cpus`) | 20 | 28 |
| Nextflow local executor memory (`executor.memory`) | 40 GB | 48 GB |
| Per-task resource limits (`process.resourceLimits`) | 20 CPUs, 40 GB | 28 CPUs, 48 GB |
| Kraken2 memory mapping | Enabled | Disabled |
| Taxonomy process CPUs | 12 | 16 |
| Characterization process CPUs | Up to 4 | Up to 4 |
| Phase 2 process CPUs | 12 | 16 |
| Process scheduling priority | `nice -n 19` and `ionice -c3` (if available) | Normal |

The taxonomy, characterization and phase 2 process labels have their own memory requests in `nextflow.config`; the values in this table are executor budgets and resource limits, **not the RAM assigned to each task**. The current label settings request 4 GB for characterization and phase 2, and 4 GB (memory-mapped Kraken2) or 9 GB (without mapping) for taxonomy, multiplied by the retry attempt where configured.

Choose the profile when launching a run. The profile name is passed as the first argument to `run.sh`; the interactive menu uses the `CLONAL_PROFILE` environment variable (default: `trabajo`). In either case, the launcher passes the selected profile to Nextflow using `-profile`.

```bash
# Interactive menu: shared-workstation profile is the default
mamba activate microbioma
python nextflow_menu.py

# Interactive menu: idle-workstation profile
CLONAL_PROFILE=completo python nextflow_menu.py

# Direct launch using an existing samplesheet
./run.sh trabajo --samplesheet /path/to/my_samplesheet.tsv
./run.sh completo --samplesheet /path/to/my_samplesheet.tsv
```

For example, `./run.sh completo --samplesheet /path/to/my_samplesheet.tsv` selects `profiles.completo` for that execution; `./run.sh trabajo ...` selects `profiles.trabajo`. The interactive menu selects the profile through `CLONAL_PROFILE` in `nextflow_menu.py`; `run.sh` passes the chosen profile to Nextflow. Both launchers apply reduced CPU/I/O scheduling priority for `trabajo`. **There is no automatic day/night scheduler or automatic profile switching.**

### If the computer has fewer resources: restore the previous laptop settings

**Do not use the current workstation budgets unchanged on a smaller computer.** The previous configuration was intended for a development laptop with **8 logical CPU threads and approximately 11 GiB of usable RAM**. It used the following values:

| Setting in `nextflow.config` | Previous `trabajo` | Previous `completo` |
|---|---:|---:|
| `executor.cpus` | 5 | 7 |
| `executor.memory` | 6 GB | 10 GB |
| `process.resourceLimits.cpus` | 5 | 7 |
| `process.resourceLimits.memory` | 6 GB | 10 GB |
| `params.kraken_memory_mapping` | `true` | `false` |

To adapt the pipeline, edit **`nextflow.config`**, specifically `profiles.trabajo` and `profiles.completo`: reduce `params.threads` so it does not exceed the CPU budget of the chosen profile; restore the `executor.*` and `process.resourceLimits.*` values above; and review the per-process `withLabel:taxonomia`, `withLabel:caracterizacion` and `withLabel:fase2` CPU/memory requests. Keep the requests compatible with the reduced limits. The previous laptop values are a **starting point, not a guarantee** that every tool or database will fit in memory.

The launcher files **`run.sh` and `nextflow_menu.py` normally do not need to be changed** merely to reduce CPUs or RAM: they select and pass the profile. Review them only if changing how profiles are selected, launching behavior, or CPU/I/O priority. If using `config/analysis.yaml`, also review its free-RAM and free-disk warning thresholds for the smaller machine; these warnings do not replace Nextflow resource limits.

Check the effective configuration from the project directory before running:

```bash
mamba activate microbioma
nextflow config -profile trabajo -flat | grep -Ei 'threads|cpus|memory|executor'
nextflow config -profile completo -flat | grep -Ei 'threads|cpus|memory|executor'
```

Make these changes **before launching a new analysis**, rather than modifying configuration files during an active run. If both workstation and laptop must be supported regularly, maintain separate Nextflow profiles or configuration files instead of repeatedly overwriting the same settings.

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

## Public sequencing datasets used or considered during development

The project uses publicly available Oxford Nanopore WGS datasets to test execution and develop bacterial characterization and clonality-comparison procedures. The tables below distinguish the **local FASTQ files visible in the project folders** from the larger public BioProjects. Listing a file does not imply that it has already been processed or validated successfully.

**Positive controls — common convention for all three organisms:** files ending in `_CONTROL.fastq.gz` are intentional duplicates of the corresponding original FASTQ files (the same basename without `_CONTROL`). They are used as **positive controls for an expected pairwise SNP distance of 0**. They are **not independent biological isolates**, new SRA accessions, or additional published samples. This is an expected validation result, not a claim that the pipeline has already reproduced it. For *S. aureus*, the locally visible control is named `CONTROL_SRR26992883.fastq.gz` (prefix rather than suffix); it serves the same purpose and is paired with `SRR26992883.fastq.gz`.

| Organism | NCBI BioProject | SRA study | Platform | Runs in supplied SRA metadata |
|---|---|---|---|---:|
| *Klebsiella pneumoniae* | [PRJNA1050168](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1050168) | SRP476597 | Oxford Nanopore GridION | 33 |
| *Staphylococcus aureus* | [PRJNA1046639](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1046639) | SRP475049 | Oxford Nanopore MinION | 15 |
| *Escherichia coli* O157:H7 | [PRJNA315192](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA315192) | — | Oxford Nanopore MinION | 5 distinct local accessions listed below |

### *Klebsiella pneumoniae*: local sequencing files

| Local file or folder | Role | Notes |
|---|---|---|
| `SRR27145110.fastq.gz` | Public ONT sample | Independent accession |
| `SRR27145111.fastq.gz` | Public ONT sample | Independent accession |
| `SRR27145112.fastq.gz` | Public ONT sample | Original for SNP-distance control |
| `SRR27145112_CONTROL.fastq.gz` | Local positive control | Duplicate of `SRR27145112.fastq.gz`; expected SNP distance **0** |
| `PRJNA1050168/` | Local project folder | Contains two items not individually identified in the screenshot; not counted as additional FASTQ files here |

The supplied SRA metadata for PRJNA1050168 contain 33 runs (`SRR27145089`–`SRR27145121`). The table above lists only the files visible in the local folder, not all 33 public runs. The cited *Klebsiella* studies provide methodological context; a direct publication-to-run correspondence for each local accession is not asserted here.

### *Staphylococcus aureus*: local sequencing files

| Local file or folder | Role | Notes |
|---|---|---|
| `SRR26992864.fastq.gz` | Public ONT sample | Independent accession |
| `SRR26992868.fastq.gz` | Public ONT sample | Independent accession; selected test dataset |
| `SRR26992883.fastq.gz` | Public ONT sample | Original for SNP-distance control |
| `CONTROL_SRR26992883.fastq.gz` | Local positive control | Duplicate of `SRR26992883.fastq.gz`; expected SNP distance **0**; uses a **prefix**, not the `_CONTROL` suffix |
| `PRJNA1046639_STAAUR/` | Local project folder | Contains two items not individually identified in the screenshot; not counted as additional FASTQ files here |

The supplied SRA metadata for PRJNA1046639 contain 15 runs (nonconsecutive accessions between `SRR26992864` and `SRR26992891`). White et al. (2024) describe the associated ONT outbreak investigation. The local positive-control file is a project-created duplicate, not a separately published accession.

### *Escherichia coli* O157:H7: published datasets and expected comparisons

The following accession-to-isolate assignments are taken from the **data availability/deposition sections of the original publications**, rather than inferred from FASTQ filenames alone:

| Local FASTQ | Published source | Isolate/case | Notes |
|---|---|---|---|
| `SRR7477813.fastq.gz` | Greig et al. (2019, 2021) | Case B (2019); Case D (2021) | ONT reads; used in both studies |
| `SRR7477814.fastq.gz` | Greig et al. (2019) | Case A | ONT reads in the 2019 two-case comparison |
| `SRR9987849.fastq.gz` | Greig et al. (2021) | Case A | ONT reads in the 2021 four-isolate outbreak study |
| `SRR9987850.fastq.gz` | Greig et al. (2021) | Case C | ONT reads in the 2021 four-isolate outbreak study |
| `SRR9987851.fastq.gz` | Greig et al. (2021) | Case B | ONT reads in the 2021 four-isolate outbreak study |
| `SRR7477813_CONTROL.fastq.gz` | Local positive control | Same isolate as `SRR7477813` | Expected pairwise SNP distance to original: **0** |

**Important distinction:** the 2019 study compared cases A and B and concluded that they were not epidemiologically linked. The 2021 study analyzed four linked outbreak isolates (A–D), with ONT accessions `SRR9987849` (A), `SRR9987851` (B), `SRR9987850` (C), and `SRR7477813` (D). Thus **`SRR7477813` is labelled Case B in the 2019 paper but Case D in the 2021 paper**; these labels are study-specific, and must not be conflated. Likewise, `SRR7477814` and `SRR9987849` are not the same accession despite both being called Case A in different papers.

**Published benchmark expectations (not pipeline results):** Greig et al. (2021) report 0 ONT-to-ONT SNP differences across the four outbreak samples after their filtering/masking strategy, whereas their Illumina analysis identified one SNP in one isolate. The studies emphasize masking prophage/repetitive regions and methylation-associated ONT errors, and careful interpretation of SNP distances. Different references, basecallers, filters, or masks may yield different counts; these published values are **comparison targets, not guaranteed outputs or completed validation**. Greig et al. (2019) additionally describe methylation-associated discrepancies between ONT and Illumina SNP calls.


The counts above describe **available records in the supplied metadata**, not the number of samples analyzed successfully, the number of independent isolates, or the number of validated clonality comparisons. For a reproducible validation summary, document the actual run IDs selected, pipeline version, reference genome, coverage/QC criteria, analysis branch, and expected versus observed results separately. FASTQ files and derived results are not stored in this Git repository.

## Repository organization

- `main.nf`, `nextflow.config`: main workflow and Nextflow configuration.
- `modules/`: Nextflow process modules.
- `bin/`, `nextflow_scripts/`: supporting analysis and workflow scripts.
- `config/`: configuration files, including database settings.
- `examples/`: input templates.
- `docs/`: supporting documentation.
- `run.sh`, `nextflow_menu.py`: execution entry points.

Large sequencing datasets, local databases, execution results, and Nextflow working directories are intentionally excluded from Git tracking. Local historical code under `_legacy/` is also excluded.

## Scientific background and methodological provenance

This is an independently assembled **Nextflow workflow** intended to implement and evaluate published approaches to bacterial WGS characterization, genomic comparison, and clonality assessment with ONT data. Its design draws on the literature below; **citing a study does not imply that its authors developed, endorsed, or validated this workflow**, or that every analysis described in that study has been implemented here.

| Publication | Relevance to the project |
|---|---|
| Hetland et al. (2025) | ONT/Illumina sequencing, assembly quality control, and genomic characterization of diverse *Klebsiella pneumoniae* species complex isolates. |
| Viehweger et al. (2021) | Context-aware genomic surveillance of *K. pneumoniae*, comparison of related isolates, variant analysis, and the importance of genomic and epidemiological context. |
| White et al. (2024) | ONT-based surveillance of *Staphylococcus aureus*, rapid MLST, core-genome variant comparisons, and phylogenetic investigation of a suspected outbreak. |
| Greig et al. (2019) | *E. coli* O157:H7 ONT/Illumina SNP comparison, methylation-associated errors, and variant masking; includes `SRR7477813` and `SRR7477814`. |
| Greig et al. (2021) | Four-isolate *E. coli* O157:H7 outbreak comparison using long reads, core-genome SNPs and prophage variation; includes `SRR9987849`, `SRR9987850`, `SRR9987851`, and `SRR7477813`. |

These publications provide **scientific rationale and comparison points**, not evidence that the current pipeline reproduces all published results. Exact algorithms, parameters, reference genomes, software versions, and outputs must be verified against the scripts and configuration in this repository. In particular, genomic similarity or small SNP distances alone must not be treated as definitive evidence of direct transmission.

### References

1. Hetland MAK, et al. (2025). *Complete genomes of 568 diverse Klebsiella pneumoniae species complex isolates from humans, animals, and marine sources in Norway from 2001 to 2020*. **Microbiology Resource Announcements**. https://doi.org/10.1128/mra.00931-24
2. Viehweger A, et al. (2021). *Context-aware genomic surveillance reveals hidden transmission of a carbapenemase-producing Klebsiella pneumoniae*. **Microbial Genomics**, 7, 000741. https://doi.org/10.1099/mgen.0.000741
3. White RT, et al. (2024). *Rapid identification and subsequent contextualization of an outbreak of methicillin-resistant Staphylococcus aureus in a neonatal intensive care unit using nanopore sequencing*. **Microbial Genomics**, 10, 001273. https://doi.org/10.1099/mgen.0.001273
4. Greig DR, Jenkins C, Gharbia SE, Dallman TJ. (2019). *Comparison of single-nucleotide variants identified by Illumina and Oxford Nanopore technologies in the context of a potential outbreak of Shiga toxin-producing Escherichia coli*. **GigaScience**, 8, giz104. https://doi.org/10.1093/gigascience/giz104
5. Greig DR, Jenkins C, Gharbia SE, Dallman TJ. (2021). *Analysis of a small outbreak of Shiga toxin-producing Escherichia coli O157:H7 using long-read sequencing*. **Microbial Genomics**, 7, 000545. https://doi.org/10.1099/mgen.0.000545

## Development, attribution, and reuse

The workflow was initiated as an independent research/software-development project in response to a general need for bacterial isolate characterization and clonality assessment. Its development and testing have used publicly accessible scientific publications and sequencing datasets. The Nextflow orchestration and project-specific integration are distinct from the external tools, databases, and published methods on which analyses may rely. Each external component remains subject to its own license and citation requirements.

**Development status:** experimental; validation is ongoing. This software must not be used as the sole basis for clinical diagnosis, infection-control decisions, or claims of direct transmission.

**License status:** no open-source license has yet been assigned to this repository. Public visibility on GitHub does not, by itself, grant permission to copy, modify, or redistribute its code. A `LICENSE` file may be added after confirming code ownership and third-party licensing obligations.
