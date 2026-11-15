# clonal-wgs-nextflow (v2)

Caracterizacion bacteriana y analisis de clonalidad a partir de lecturas ONT.

## Lanzar (partiendo de cero)

```bash
conda activate microbioma
python nextflow_menu.py                      # perfil 'trabajo' (uso diario)
CLONAL_PROFILE=completo python nextflow_menu.py   # noches / equipo libre
```

El menu pregunta los FASTQ y las especies, crea la `samplesheet.tsv` del estudio en
`results/nextflow_runs/<estudio>/` y lanza Nextflow con el perfil elegido.

## Lanzar directamente (si ya tienes una samplesheet)

`examples/samplesheet_fastq.tsv` es solo una plantilla: sus rutas no existen.

```bash
./run.sh trabajo --samplesheet /ruta/a/mi_samplesheet.tsv
```

`run.sh` lanza siempre con `-resume`.

## Probar el flujo sin datos reales (-stub-run)

```bash
mkdir -p /tmp/prueba && cd /tmp/prueba
touch A.fastq.gz B.fastq.gz
printf 'sample\tspecies\tfastq\tassembly\nA\tEscherichia coli\t/tmp/prueba/A.fastq.gz\t\nB\tEscherichia coli\t/tmp/prueba/B.fastq.gz\t\n' > sheet.tsv
cd -   # volver a la carpeta del proyecto
./run.sh trabajo --samplesheet /tmp/prueba/sheet.tsv --outdir /tmp/prueba/out -stub-run
```

## Perfiles (equipo de 8 hilos, ~11 GiB RAM)

| | trabajo | completo |
|---|---|---|
| Hilos / RAM del pipeline | 5 / 6 GB | 7 / 10 GB |
| Kraken2 | `--memory-mapping` | base en RAM |
| Prioridad | `nice`/`ionice` bajos | normal |

Si un proceso muere por falta de memoria (codigos 137/139/140) se reintenta hasta 2 veces con mas RAM, siempre por debajo del tope del perfil.

## Parametros utiles

- `--threads N`: hilos por proceso (el perfil ya fija un valor).
- `--publish_clean_fastq true`: copia los FASTQ limpios a `results/` (por defecto no, ocupan mucho).
- `--run_phase2 false`: solo fase 1 y caracterizacion.

## Informes de ejecucion

En `results/`: `pipeline_trace.tsv`, `pipeline_timeline.html`, `pipeline_execution.html`.
