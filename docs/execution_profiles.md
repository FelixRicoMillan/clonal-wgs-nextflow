# Execution profiles and resource configuration

The workflow provides two execution profiles defined in `nextflow.config` (`profiles.trabajo` and `profiles.completo`).

Profile selection is manual and does not depend on the time of day.

## High-resource configuration example

The following configuration example targets a workstation with 32 logical CPU threads and 64 GB RAM.

The `trabajo` profile leaves more resources available for interactive work, while `completo` is intended for dedicated or idle workstations.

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

The taxonomy, characterization and phase 2 process labels have their own memory requests in `nextflow.config`. The values in this table are executor budgets and resource limits, **not the RAM assigned to each task**.

The current label settings request 4 GB for characterization and phase 2, and 4 GB (memory-mapped Kraken2) or 9 GB (without mapping) for taxonomy, multiplied by the retry attempt where configured.

## Profile selection and execution

Choose the profile when launching a run. The profile name is passed as the first argument to `run.sh`; the interactive menu uses the `CLONAL_PROFILE` environment variable (default: `trabajo`).

In either case, the launcher passes the selected profile to Nextflow using `-profile`.

```bash
# Interactive menu: shared-workstation profile
mamba activate microbioma
python nextflow_menu.py

# Interactive menu: idle-workstation profile
CLONAL_PROFILE=completo python nextflow_menu.py

# Direct launch using an existing samplesheet
./run.sh trabajo --samplesheet /path/to/my_samplesheet.tsv
./run.sh completo --samplesheet /path/to/my_samplesheet.tsv
```

Both launchers apply reduced CPU/I/O scheduling priority for `trabajo`.

**There is no automatic day/night scheduler or automatic profile switching.**

## Low-resource configuration example

Do not use the high-resource configuration unchanged on a smaller computer.

The following configuration provides a starting point for systems with 8 logical CPU threads and approximately 11 GiB of usable RAM.

| Setting in `nextflow.config` | Example `trabajo` | Example `completo` |
|---|---:|---:|
| `executor.cpus` | 5 | 7 |
| `executor.memory` | 6 GB | 10 GB |
| `process.resourceLimits.cpus` | 5 | 7 |
| `process.resourceLimits.memory` | 6 GB | 10 GB |
| `params.kraken_memory_mapping` | `true` | `false` |

## Adapting computational resources

To adapt the pipeline, edit `nextflow.config`, specifically `profiles.trabajo` and `profiles.completo`:

- Reduce `params.threads` so it does not exceed the CPU budget of the chosen profile.
- Apply appropriate `executor.*` and `process.resourceLimits.*` values.
- Review the per-process `withLabel:taxonomia`, `withLabel:caracterizacion` and `withLabel:fase2` CPU and memory requests.
- Keep process resource requests compatible with the selected limits.

The low-resource configuration values are a **starting point, not a guarantee** that every tool or database will fit in memory.

The launcher files `run.sh` and `nextflow_menu.py` normally do not need to be changed merely to reduce CPUs or RAM: they select and pass the profile.

Review them only if changing how profiles are selected, launching behavior, or CPU/I/O priority.

If using `config/analysis.yaml`, also review its free-RAM and free-disk warning thresholds. These warnings do not replace Nextflow resource limits.

## Checking the effective configuration

Check the effective configuration from the project directory before running:

```bash
mamba activate microbioma

nextflow config -profile trabajo -flat | grep -Ei 'threads|cpus|memory|executor'

nextflow config -profile completo -flat | grep -Ei 'threads|cpus|memory|executor'
```

Make these changes **before launching a new analysis**, rather than modifying configuration files during an active run.

If multiple computing environments must be supported regularly, maintain separate Nextflow profiles or configuration files instead of repeatedly overwriting the same settings.

## Memory management and retry behavior

In `nextflow.config`, `executor.cpus`, `executor.memory`, and `process.resourceLimits` define scheduling budgets and per-task resource requests and limits.

They **do not constitute a strict operating-system-wide memory cap**. Real memory usage depends on the tools and input data.

For exit statuses 137, 139, or 140, the workflow is configured to retry up to two times with increased memory requests, capped by the selected profile's `process.resourceLimits`.

These exit statuses do not, by themselves, establish that an out-of-memory condition occurred.

---

[Return to the main README](../README.md)
