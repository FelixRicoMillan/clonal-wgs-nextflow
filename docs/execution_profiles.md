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
