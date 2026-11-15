#!/usr/bin/env bash
# Build a conservative prophage/mobile-element BED from a GFF3 annotation.
# Does NOT infer prophages de novo. With no annotation, emits an empty BED.
set -euo pipefail
[[ $# -ge 2 && $# -le 3 ]] || { echo "Uso: $0 <annotation.gff3|none> <output.bed> [extra.bed]" >&2; exit 1; }
GFF="$1"; OUT="$2"; EXTRA="${3:-}"
TMP="$(mktemp)"; trap 'rm -f "$TMP"' EXIT
: > "$TMP"
if [[ "$GFF" != "none" && -s "$GFF" ]]; then
  awk -F'\t' -v OFS='\t' 'BEGIN{IGNORECASE=1}
    $0!~/^#/ && NF>=9 && ($3 ~ /prophage|mobile_genetic_element|integrated_mobile_element/ || $9 ~ /prophage|phage|mobile element|integrated mobile/) {
      s=$4-1; if(s<0)s=0; print $1,s,$5
    }' "$GFF" >> "$TMP"
fi
[[ -n "$EXTRA" && -s "$EXTRA" ]] && cat "$EXTRA" >> "$TMP"
if [[ -s "$TMP" ]]; then sort -k1,1 -k2,2n "$TMP" | bedtools merge -i - > "$OUT"; else : > "$OUT"; fi
n=$(wc -l < "$OUT"); bp=$(awk '{s+=$3-$2} END{print s+0}' "$OUT")
echo "Máscara profago/móvil: $n regiones; $bp bp ($OUT)" >&2
