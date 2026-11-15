#!/usr/bin/env bash
# Lanzador del pipeline.
#   ./run.sh trabajo  --samplesheet examples/mi_hoja.tsv      (uso diario, prioridad baja)
#   ./run.sh completo --samplesheet examples/mi_hoja.tsv      (todos los recursos)
# Cualquier otro argumento se pasa tal cual a Nextflow (p. ej. --run_phase2 false, -stub-run).
# Siempre usa -resume: lo ya calculado se reutiliza.
set -euo pipefail
cd "$(dirname "$0")"

PERFIL="${1:-}"
case "$PERFIL" in
  trabajo|completo) shift ;;
  *) echo "Uso: $0 {trabajo|completo} [opciones de nextflow]  (p. ej. --samplesheet hoja.tsv)" >&2; exit 2 ;;
esac

PRIO=()
if [ "$PERFIL" = "trabajo" ]; then
  # Los procesos hijos heredan la prioridad: el navegador y demas van primero.
  PRIO=(nice -n 19)
  command -v ionice >/dev/null 2>&1 && PRIO+=(ionice -c3)
fi

exec "${PRIO[@]}" nextflow run main.nf -profile "$PERFIL" -resume "$@"
