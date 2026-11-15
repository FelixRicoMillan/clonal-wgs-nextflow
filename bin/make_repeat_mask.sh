#!/usr/bin/env bash
# Self-alignment repeat mask. PAF col11 is alignment block length (NOT matches).
set -euo pipefail
[[ $# -eq 3 ]] || { echo "Uso: $0 <reference.fasta> <min_block_bp> <output.bed>" >&2; exit 1; }
REF="$1"; MIN_LEN="$2"; OUT="$3"; THREADS="${THREADS:-4}"
TMP="$(mktemp)"; trap 'rm -f "$TMP"' EXIT
minimap2 -X -D -P -x asm20 -t "$THREADS" "$REF" "$REF" > "$TMP" 2>/dev/null
awk -v OFS='\t' -v m="$MIN_LEN" '
  $11>=m && $1!="" && $6!="" {print $1,$3,$4; print $6,$8,$9}
' "$TMP" | awk '$3>$2' | sort -k1,1 -k2,2n | bedtools merge -i - > "$OUT"
n=$(wc -l < "$OUT"); bp=$(awk '{s+=$3-$2} END{print s+0}' "$OUT")
echo "Máscara repetitiva: $n regiones; $bp bp ($OUT)" >&2
