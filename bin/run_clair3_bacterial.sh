#!/usr/bin/env bash
set -euo pipefail
[[ $# -eq 5 ]] || { echo "Uso: $(basename "$0") BAM REF OUTDIR MODEL THREADS" >&2; exit 2; }
BAM="$1"; REF="$2"; OUT="$3"; MODEL="$4"; THREADS="$5"
ENVNAME="clair3_env"
# Prefijo del entorno: CLAIR3_ENV_PREFIX (lo exporta run_phase2_legacy.sh) o, por defecto, el de siempre.
PREFIX="${CLAIR3_ENV_PREFIX:-/home/frc/miniforge3/envs/$ENVNAME}"
RUNNER="$PREFIX/bin/run_clair3.py"
CONDA="${CONDA_EXE:-$(command -v conda || echo /home/frc/miniforge3/bin/conda)}"
[[ -s "$BAM" && -s "$REF" && -d "$MODEL" && -f "$RUNNER" ]] || { echo "ERROR: entrada/modelo/runner Clair3 no válido" >&2; exit 3; }
[[ -s "$BAM.bai" ]] || samtools index "$BAM"; [[ -s "$REF.fai" ]] || samtools faidx "$REF"; mkdir -p "$OUT"
BAM="$(readlink -f "$BAM")"; REF="$(readlink -f "$REF")"; MODEL="$(readlink -f "$MODEL")"; OUT="$(cd "$OUT" && pwd)"
ARGS=(--bam_fn="$BAM" --ref_fn="$REF" --threads="$THREADS" --platform=ont --model_path="$MODEL" --output="$OUT" --include_all_ctgs --haploid_precise --no_phasing_for_fa --call_snp_only)
if [[ -x "$CONDA" ]]; then exec "$CONDA" run --no-capture-output -p "$PREFIX" python "$RUNNER" "${ARGS[@]}"; fi
export PATH="$PREFIX/bin:$PATH"; export CONDA_PREFIX="$PREFIX"; exec "$PREFIX/bin/python" "$RUNNER" "${ARGS[@]}"
