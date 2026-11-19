#!/usr/bin/env bash
# Fase 2 desatendida. Reutiliza sin alterar la lógica analítica core-SNP del legacy.
set -euo pipefail

# =============================================================================
# UTILIDADES DE LOG Y CONTROL DE ERRORES
# =============================================================================
log() {
    printf '\n=== [%s] %s ===\n' "$(date +%H:%M:%S)" "$*"
}
fmt_elapsed() {
    local s="$1"
    printf '%02d:%02d:%02d' $((s/3600)) $(((s%3600)/60)) $((s%60))
}
progress() {
    printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"
}
heartbeat_wait() {
    local pid="$1" label="$2" start="$3" interval="${PROGRESS_INTERVAL:-120}"
    local tick="${PROGRESS_POLL:-2}" waited=0
    # Se comprueba el proceso cada $tick s (antes: una sola espera de $interval s, que
    # alargaba cada paso hasta 2 min y falseaba su duración). El aviso sale cada $interval s.
    while kill -0 "$pid" 2>/dev/null
    do
        sleep "$tick" || true
        waited=$((waited+tick))
        if (( waited >= interval )) && kill -0 "$pid" 2>/dev/null
        then
            waited=0
            local now elapsed
            now=$(date +%s)
            elapsed=$((now-start))
            progress "... $label sigue en ejecución | transcurrido $(fmt_elapsed "$elapsed")"
        fi
    done
    local rc=0
    wait "$pid" || rc=$?
    local now elapsed
    now=$(date +%s)
    elapsed=$((now-start))
    if (( rc == 0 ))
    then
        progress "OK  $label | $(fmt_elapsed "$elapsed")"
    else
        progress "ERROR $label | código=$rc | $(fmt_elapsed "$elapsed")"
        return "$rc"
    fi
}
run_bg() {
    local label="$1" logfile="$2"
    shift 2
    local start pid
    start=$(date +%s)
    progress "RUN $label"
    "$@" >"$logfile" 2>&1 & pid=$!
    heartbeat_wait "$pid" "$label" "$start"
}
die() {
    echo "ERROR: $*" >&2
    exit 1
}
need() {
    command -v "$1" >/dev/null 2>&1 || die "Falta '$1' en PATH"
}
# =============================================================================
# DEPENDENCIAS Y CONFIGURACIÓN GENERAL
# =============================================================================
for x in minimap2 samtools bcftools mosdepth bedtools seqkit python3 curl
do
    need "$x"
done
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
MANIFEST="${1:-}"
OUT="${2:-}"
[[ -s "$MANIFEST" ]] || die "Manifest Fase 2 no encontrado: $MANIFEST"
[[ -n "$OUT" ]] || die "Falta directorio de salida Fase 2"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
MANIFEST="$(readlink -f "$MANIFEST")"
MIN_DEPTH="${MIN_DEPTH:-10}"
MIN_MAPQ="${MIN_MAPQ:-20}"
MIN_AF="${MIN_AF:-0.80}"
MIN_BQ="${MIN_BQ:-5}"
HOMOPOLYMER_LEN="${HOMOPOLYMER_LEN:-7}"
THREADS="${THREADS:-4}"
# minimap2 y samtools sort corren simultaneamente en una tuberia.
# Repartir hilos evita solicitar 2*THREADS a un unico proceso Nextflow.
# Reservamos al menos uno para cada herramienta.
if [[ "$THREADS" =~ ^[0-9]+$ ]] && (( THREADS >= 2 )); then
    MAP_THREADS=$(( (THREADS * 3) / 4 ))
    (( MAP_THREADS < 1 )) && MAP_THREADS=1
    SORT_THREADS=$(( THREADS - MAP_THREADS ))
else
    MAP_THREADS=1
    SORT_THREADS=1
fi
AUTO_MAX_REFERENCES="${AUTO_MAX_REFERENCES:-8}"
SIGNAL_DIR="${SIGNAL_DIR:-}"
REF_SELECTION_MODE="auto"
FIXED_REFERENCE="${FIXED_REFERENCE:-}"
FIXED_REFERENCE_PATH="${FIXED_REFERENCE_PATH:-}"
FIXED_REFERENCE_CHR="${FIXED_REFERENCE_CHR:-true}"
FIXED_REFERENCE_DESC="${FIXED_REFERENCE_DESC:-fixed study reference}"
CLAIR3_ENV="clair3_env"
CLAIR3_ENV_PREFIX="${CLAIR3_ENV_PREFIX:-/home/frc/miniforge3/envs/$CLAIR3_ENV}"
CLAIR3_MODELS_DIR="$CLAIR3_ENV_PREFIX/bin/models"
ENABLE_GATK="${ENABLE_GATK:-false}"
GATK_JAR="${GATK_JAR:-}"
ENABLE_CLAIR3="${ENABLE_CLAIR3:-true}"
CLAIR3_MODEL="${CLAIR3_MODEL:-auto}"
CLAIR3_MODEL_PATH="${CLAIR3_MODEL_PATH:-}"
CLONAL_NONINTERACTIVE=1
if [[ "$ENABLE_GATK" == true ]]; then
    need java
    [[ -s "$GATK_JAR" ]] || die "GATK activado pero no existe GenomeAnalysisTK.jar: $GATK_JAR"
    GATK_JAR="$(readlink -f "$GATK_JAR")"
fi

# =============================================================================
# LECTURA Y VALIDACIÓN DEL MANIFEST DE FASE 2
# =============================================================================
FINAL_IDS=()
FINAL_FQ=()
FINAL_SPECIES=()
while IFS=$'\t' read -r id fq sp
do
    [[ "$id" == sample ]] && continue
    [[ -n "$id" && -s "$fq" && -n "$sp" ]] || die "Manifest inválido: $id | $fq | $sp"
    FINAL_IDS+=("$id")
    FINAL_FQ+=("$fq")
    FINAL_SPECIES+=("$sp")
done < "$MANIFEST"
((${#FINAL_IDS[@]}>=2)) || die "Fase 2 requiere al menos 2 aislados caracterizados"
for i in "${!FINAL_SPECIES[@]}"
do
    for j in "${!FINAL_SPECIES[@]}"
    do
        [[ "${FINAL_SPECIES[$i]}" == "${FINAL_SPECIES[$j]}" ]] || die "Fase 2 automática requiere aislados de la misma especie"
    done
done
for f in compute_snp_distance.py compute_clair3_snp_distance.py methylation_motif_sensitivity.py run_clair3_bacterial.sh summarize_four_branches.py make_repeat_mask.sh make_prophage_mask.sh analyze_ont_artifacts.py discover_references.py reference_group_qc.py select_reference.py analyze_methylation.py build_snp_matrix.py build_tree.py pipeline_summary.py render_report.py make_homopolymer_mask.py
do
    [[ -f "$SCRIPT_DIR/$f" ]] || die "Falta $SCRIPT_DIR/$f"
done
PIPELINE_START=$(date +%s)
cd "$OUT"
if [[ -s selected_reference.tsv ]]; then
    previous="$(awk -F'\t' 'NR==2 {print $2}' selected_reference.tsv)"
    if [[ -n "$FIXED_REFERENCE" && -n "$previous" && "$previous" != "$FIXED_REFERENCE" ]]; then
        die "Referencia diferente a la utilizada anteriormente ($previous). Crea otra validación; no se reutilizarán BAM/VCF."
    fi
fi
printf 'species\taccession\tchromosome_only\tdescription\tbaseline_sample\n' > selected_reference.tsv

# =============================================================================
# CLAIR3: RESOLUCIÓN DEL MODELO ONT
# =============================================================================
resolve_clair3_model() {
    local fq="${1:-}" hint="" chemistry="" caller="" version=""
    [[ "$ENABLE_CLAIR3" == true ]] || return 1
    [[ -n "$CLAIR3_MODEL_PATH" && -d "$CLAIR3_MODEL_PATH" ]] && { printf '%s\n' "$CLAIR3_MODEL_PATH"; return 0; }
    [[ -d "$CLAIR3_MODELS_DIR" && -r "$fq" ]] || return 1
    if [[ "$fq" == *.gz ]]
    then
        hint="$(gzip -cd "$fq" 2>/dev/null | awk 'NR%4==1{print;if(++n==40)exit}' || true)"
    else
        hint="$(awk 'NR%4==1{print;if(++n==40)exit}' "$fq" 2>/dev/null || true)"
    fi
    hint="$(printf '%s\n%s\n' "$fq" "$hint" | tr '[:upper:]' '[:lower:]')"
    if grep -Eq 'r10\.4\.1|r1041|r10_4_1' <<<"$hint"
    then
        chemistry="r1041"
    elif grep -Eq 'r9\.4\.1|r941|r9_4_1|r9\.4([^0-9]|$)' <<<"$hint"
    then
        chemistry="r941"
    else
        return 1
    fi
    if grep -Eq '(^|[^a-z])sup([^a-z]|$)|super[-_ ]?accurate' <<<"$hint"
    then
        caller="sup"
    elif grep -Eq '(^|[^a-z])hac([^a-z]|$)|high[-_ ]?accuracy' <<<"$hint"
    then
        caller="hac"
    else
        return 1
    fi
    version="$(grep -Eo 'v[0-9]+([._][0-9]+){1,2}' <<<"$hint" | head -1 | tr '.' '0' || true)"
    mapfile -t C3C < <(find "$CLAIR3_MODELS_DIR" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | grep -E "^${chemistry}.*_${caller}(_|$)" | sort)
    ((${#C3C[@]})) || return 1
    if [[ -n "$version" ]]
    then
        mapfile -t C3E < <(printf '%s\n' "${C3C[@]}" | grep -F "_${version}" || true)
        ((${#C3E[@]}==1)) && { printf '%s\n' "$CLAIR3_MODELS_DIR/${C3E[0]}"; return 0; }
    fi
    ((${#C3C[@]}==1)) && { printf '%s\n' "$CLAIR3_MODELS_DIR/${C3C[0]}"; return 0; }
    return 1
}

choose_clair3_model_interactive() {
    local sample="$1" ans n k
    if [[ "${CLONAL_NONINTERACTIVE:-0}" == "1" ]]
    then
        # Esta función puede ejecutarse dentro de una sustitución de comando
        # (C3MODEL="$(...)"). Los mensajes informativos deben ir a stderr
        # para que nunca se interpreten como la ruta de un modelo Clair3.
        progress "SKIP Clair3 $sample: modelo AUTO no determinable en modo desatendido" >&2
        return 1
    fi
    echo "Clair3 AUTO no puede determinar con seguridad el modelo para $sample." >/dev/tty
    echo "1) Elegir manualmente un modelo instalado" >/dev/tty
    echo "2) Omitir Clair3 para esta muestra y continuar" >/dev/tty
    read -rp "Opción [2]: " ans </dev/tty
    ans="${ans:-2}"
    [[ "$ans" == 1 ]] || return 1
    mapfile -t C3F < <(find "$CLAIR3_MODELS_DIR" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
    for j in "${!C3F[@]}"
    do
        printf '  %d) %s\n' "$((j+1))" "${C3F[$j]}" >/dev/tty
    done
    read -rp "Modelo [número]: " n </dev/tty
    [[ "$n" =~ ^[0-9]+$ ]] || return 1
    k=$((10#$n-1))
    ((k>=0 && k<${#C3F[@]})) || return 1
    printf '%s\n' "$CLAIR3_MODELS_DIR/${C3F[$k]}"
}

# REFERENCIAS GENÓMICAS
# -----------------------------------------------------------------------------
# Catálogo de referencias candidatas por especie. Para E. coli se mantienen
# varias referencias para estudiar sensibilidad de la distancia SNP a la
# elección del genoma de referencia.
refs_for() {
    PYTHONPATH="$SCRIPT_DIR${PYTHONPATH:+:$PYTHONPATH}" python3 - "$1" <<'PYREF'
import sys
from species.registry import get_species_config
for accession, chrom, description in get_species_config(sys.argv[1]).get('legacy_reference_candidates', []):
    print(f"{accession}|{str(chrom).lower()}|{description}")
PYREF
}

# Descarga la referencia elegida. Para accesiones GCF/GCA utiliza NCBI
# Datasets; para accesiones nucleotídicas utiliza EDirect/EUtils mediante curl.
# Si CHR=true se eliminan secuencias cuyo encabezado contiene 'plasmid', de
# forma que la comparación clonal se concentre en el cromosoma.
download_ref() {
    local acc="$1" chr="$2" rd="$3"
    mkdir -p "$rd"
    if [[ -n "$FIXED_REFERENCE_PATH" && "$acc" == "$FIXED_REFERENCE" ]]; then
        [[ -s "$FIXED_REFERENCE_PATH" ]] || die "FASTA local no encontrado: $FIXED_REFERENCE_PATH"
        local source_sha existing_sha
        source_sha="$(sha256sum "$FIXED_REFERENCE_PATH" | cut -d' ' -f1)"
        if [[ -s "$rd/$acc.fasta" ]]; then
            existing_sha="$(sha256sum "$rd/$acc.fasta" | cut -d' ' -f1)"
            [[ "$source_sha" == "$existing_sha" ]] || die "Referencia local cambió respecto al FASTA ya procesado: $rd"
        else
            cp "$FIXED_REFERENCE_PATH" "$rd/$acc.fasta"
            samtools faidx "$rd/$acc.fasta"
        fi
        return
    fi
    [[ -s "$rd/$acc.fasta" ]] && return
    log "Descargando $acc"
    if [[ "$acc" == GCF_* || "$acc" == GCA_* ]]
    then
        need datasets
        (cd "$rd"
        datasets download genome accession "$acc" --include genome,gff3 --filename x.zip
        unzip -oq x.zip -d dl
        find dl -name '*.fna' -exec cat {} + \
        > "$acc.raw.fasta"
        find dl -name '*.gff' -o -name '*.gff3' | head -1 | xargs -r cp -t .
        rm -rf x.zip dl)
    else
        curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" -o "$rd/$acc.raw.fasta"
        curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=gff3&retmode=text" -o "$rd/$acc.gff3" || true
    fi
    if [[ "$chr" == true ]]
    then
        seqkit grep -v -r -n -i -p plasmid "$rd/$acc.raw.fasta" > "$rd/$acc.fasta"
    else
        mv "$rd/$acc.raw.fasta" "$rd/$acc.fasta"
    fi
    samtools faidx "$rd/$acc.fasta"
}
# -----------------------------------------------------------------------------
# MAPPING, GENOMA CALLABLE Y LLAMADA DE VARIANTES
# -----------------------------------------------------------------------------
# Cada muestra del grupo se procesa contra EXACTAMENTE la misma referencia.
# Esto es esencial para que las distancias SNP entre muestras sean comparables.
process_sample() {
    local id="$1" fq="$2" rd="$3" ref="$4" sample_no="${5:-?}" sample_total="${6:-?}"
    local od="$rd/$id"
    mkdir -p "$od"
    # minimap2 -ax map-ont: preset específico para lecturas Oxford Nanopore.
    progress "[MAPPING $sample_no/$sample_total] $id"
    if [[ -s "$od/$id.sorted.bam" ]]
    then
        progress "SKIP mapping $id (BAM existente)"
    else
        local st pid
        st=$(date +%s)
        progress "RUN minimap2 + samtools sort $id"
        { minimap2 -ax map-ont -t "$MAP_THREADS" "$ref" "$fq" | samtools sort -@ "$SORT_THREADS" -o "$od/$id.sorted.bam" -
    } >"$od/$id.mapping.log" 2>&1 & pid=$!
    heartbeat_wait "$pid" "mapping $id" "$st"
    samtools index "$od/$id.sorted.bam"
fi
# mosdepth calcula profundidad usando solo alineamientos con MAPQ >= MIN_MAPQ.
# El BED callable contiene posiciones con profundidad >= MIN_DEPTH.
progress "[CALLABLE $sample_no/$sample_total] $id"
if [[ -s "$od/$id.callable.bed" ]]
then
    progress "SKIP callable $id (BED existente)"
else
    run_bg "mosdepth $id" "$od/$id.mosdepth.run.log" mosdepth --by 1 -Q "$MIN_MAPQ" --quantize "0:${MIN_DEPTH}:1000000:" "$od/$id" "$od/$id.sorted.bam"
    zcat "$od/$id.quantized.bed.gz" | awk -v d="$MIN_DEPTH" -v OFS='\t' '$4==d":1000000"{print $1,$2,$3}' > "$od/$id.callable.bed"
fi
# bcftools genera un VCF SOLO de variantes (-v), con ploidía 1 apropiada para
# bacterias haploides. AD y DP se conservan para aplicar posteriormente DP/AF.
progress "[VARIANTES $sample_no/$sample_total] $id"
if [[ -s "$od/$id.vcf.gz" ]]
then
    progress "SKIP variantes $id (VCF existente)"
else
    local st pid
    st=$(date +%s)
    progress "RUN bcftools SNP calling $id"
    { bcftools mpileup -Ou --threads "$THREADS" -a FORMAT/AD,FORMAT/DP -q "$MIN_MAPQ" -Q "$MIN_BQ" -d 400 -f "$ref" "$od/$id.sorted.bam" | bcftools call -Ou -m -v --ploidy 1 | bcftools norm -Ou -f "$ref" | bcftools sort -Oz -o "$od/$id.vcf.gz"
} >"$od/$id.bcftools.log" 2>&1 & pid=$!
heartbeat_wait "$pid" "bcftools $id" "$st"
bcftools index -t "$od/$id.vcf.gz"
fi
}
# -----------------------------------------------------------------------------
# COMPARACIÓN POR PARES Y SENSIBILIDAD A LA REFERENCIA
# -----------------------------------------------------------------------------
# Una fila por par y referencia. Esto permite comprobar si la distancia SNP es
# estable frente a distintas referencias razonables de la misma especie.
printf 'sample_a\tsample_b\tspecies\treference\tcallable_shared_bp\tsnp_distance\tsnp_per_mbp\tmin_dp\tmin_af\n' > all_references_comparison.tsv
# Solo se comparan entre sí muestras agrupadas en la misma especie.
mapfile -t SPECIES_UNIQ < <(printf '%s\n' "${FINAL_SPECIES[@]}" | sort -u)
for SP in "${SPECIES_UNIQ[@]}"
do
    IDX=()
    for i in "${!FINAL_SPECIES[@]}"
    do
        [[ "${FINAL_SPECIES[$i]}" == "$SP" ]] && IDX+=("$i")
    done
    ((${#IDX[@]}>=2)) || { echo "[$SP] solo ${#IDX[@]} muestra: sin comparación por pares"
    continue
}
echo
echo "=== Referencias para $SP ==="
AUTO_SELECT=false
mapfile -t CANDS < <(refs_for "$SP")
BASE_IDX="${IDX[0]}"
BASE_ID="${FINAL_IDS[$BASE_IDX]}"
BASE_FQ="${FINAL_FQ[$BASE_IDX]}"
if ((${#CANDS[@]}))
then
    for i in "${!CANDS[@]}"
    do
        IFS='|' read -r a c d <<<"${CANDS[$i]}"
        echo "$((i+1))) $a -- $d"
    done
fi
if [[ -n "$FIXED_REFERENCE" ]]
then
    CH="fixed"
else
    case "$REF_SELECTION_MODE" in
        auto) CH="auto" ;;
        manual)
        ((${#CANDS[@]})) || die "No hay catálogo curado para selección manual de $SP; usa PERSONALIZADA"
        read -rp "Elige [1,2,... | todas] para $SP: " CH
        ;;
        custom) CH="0" ;;
        *) die "Modo de referencia interno inválido: $REF_SELECTION_MODE" ;;
    esac
fi
# Normaliza la respuesta y la valida ANTES de cualquier operación aritmética.
# Esto evita que entradas no numéricas (p. ej. auto/.auto) lleguen a $((...)).
CH="${CH:-auto}"
CH="$(printf '%s' "$CH" | xargs | tr '[:upper:]' '[:lower:]')"
[[ "$CH" == .auto ]] && CH="auto"   # tolerancia defensiva a un punto inicial accidental
SELECT=()
case "$CH" in
    fixed)
    SELECT=("$FIXED_REFERENCE|$FIXED_REFERENCE_CHR|$FIXED_REFERENCE_DESC")
    progress "Referencia fija del estudio para $SP: $FIXED_REFERENCE"
    ;;
    auto)
    # AUTO real: consulta NCBI Datasets en Internet para la especie exacta.
    # Busca primero los NCBI RefSeq Reference genomes. Si existen, usa SOLO esos.
    # Los genomas completos RefSeq se usan únicamente como fallback cuando NCBI
    # no define ningún Reference genome para el taxón.
    # La búsqueda NO elige la referencia final: todas las candidatas recuperadas
    # se evalúan contra TODAS las muestras del grupo y select_reference.py elige
    # después una única referencia común según el QC agregado.
    DISC="reference_candidates_${SP// /_}.ncbi.tsv"
    progress "AUTO: buscando referencias candidatas de $SP en NCBI Datasets..."
    if python3 "$SCRIPT_DIR/discover_references.py" "$SP" "$DISC" --max-candidates "$AUTO_MAX_REFERENCES"
    then
        mapfile -t SELECT < <(awk -F'\t' 'NR>1 && $1!="" {print $1"|"$2"|"$3}' "$DISC")
    else
        echo "AVISO: descubrimiento NCBI falló; se usa el catálogo curado como fallback." >&2
        SELECT=("${CANDS[@]}")
    fi
    ((${#SELECT[@]} > 0)) || die "No se encontraron referencias candidatas para selección automática de $SP"
    echo "Candidatas que pasarán a QC de grupo:"
    for i in "${!SELECT[@]}"
    do
        IFS='|' read -r a c d <<<"${SELECT[$i]}"
        echo "  $((i+1))) $a -- $d"
    done
    AUTO_SELECT=true
    ;;
    todas)
    ((${#CANDS[@]} > 0)) || die "No hay referencias candidatas para $SP"
    SELECT=("${CANDS[@]}")
    ;;
    0)
    read -rp "Accession: " a
    [[ -n "$a" ]] || die "Accession vacía"
    read -rp "Solo cromosoma [true/false]: " c
    c="${c:-false}"
    [[ "$c" == true || "$c" == false ]] || die "Solo cromosoma debe ser true o false"
    SELECT+=("$a|$c|custom")
    ;;
    *)
    IFS=',' read -ra nums <<<"$CH"
    for n in "${nums[@]}"
    do
        n="$(printf '%s' "$n" | xargs)"
        [[ "$n" =~ ^[0-9]+$ ]] || die "Selección de referencia inválida: '$n'. Usa auto, todas, 0 o números como 1,2."
        k=$((10#$n - 1))
        (( k >= 0 && k < ${#CANDS[@]} )) || die "Referencia fuera de rango: $n"
        SELECT+=("${CANDS[$k]}")
    done
    ;;
esac
# Para cada referencia: descarga/prepara FASTA, genera máscaras y procesa todas
# las muestras del grupo antes de iniciar las comparaciones por pares.
# Selección inicial de UNA referencia usando exclusivamente la muestra basal.
if [[ "$AUTO_SELECT" == true ]]
then
    MET="reference_selection_${SP// /_}.per_sample.tsv"
    printf 'sample\treference\tmapped_reads\ttotal_reads\tmean_depth\tcallable_bp\n' > "$MET"
    CAND_NO=0
    CAND_TOTAL=${#SELECT[@]}
    for R0 in "${SELECT[@]}"
    do
        CAND_NO=$((CAND_NO+1))
        IFS='|' read -r A0 C0 D0 <<<"$R0"
        progress "[AUTO REFERENCIA $CAND_NO/$CAND_TOTAL] evaluando $A0"
        RD0="ref_${A0}"
        download_ref "$A0" "$C0" "$RD0"
        RF0="$RD0/$A0.fasta"
        SA="$BASE_ID"
        FQ0="$BASE_FQ"
        QD="$RD0/qc_$SA"
        mkdir -p "$QD"
        BM="$QD/$SA.bam"
        if [[ ! -s "$BM" ]]
        then
            minimap2 -ax map-ont -t "$MAP_THREADS" "$RF0" "$FQ0" 2>"$QD/mapping.log" | samtools sort -@ "$SORT_THREADS" -o "$BM" -
            samtools index "$BM"
        fi
        TOTAL=$(seqkit stats -T "$FQ0" | awk 'NR==2{print $4}')
        MAPPED=$(samtools view -c -F 2308 -q "$MIN_MAPQ" "$BM")
        read -r MEAN CALL <<<"$(samtools depth -a -Q "$MIN_MAPQ" "$BM" | awk -v m="$MIN_DEPTH" '{s+=$3;n++;if($3>=m)c++}END{printf "%.3f %d",(n?s/n:0),c+0}')"
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$SA" "$A0" "$MAPPED" "$TOTAL" "$MEAN" "$CALL" >> "$MET"
    done
    GM="reference_selection_${SP// /_}.group.tsv"
    RK="reference_selection_${SP// /_}.ranking.tsv"
    python3 "$SCRIPT_DIR/reference_group_qc.py" "$MET" "$GM"
    python3 "$SCRIPT_DIR/select_reference.py" "$GM" "$RK"
    BEST=$(awk -F'\t' 'NR==2{print $2}' "$RK")
    progress "Referencia común seleccionada automáticamente para $SP: $BEST"
    KEEP=()
    for R0 in "${SELECT[@]}"
    do
        [[ "$R0" == "$BEST|"* ]] && KEEP+=("$R0")
    done
    SELECT=("${KEEP[@]}")
fi
((${#SELECT[@]} > 0)) || die "No quedó ninguna referencia seleccionada para $SP"
IFS='|' read -r SEL_ACC SEL_CHR SEL_DESC <<<"${SELECT[0]}"
printf '%s\t%s\t%s\t%s\t%s\n' "$SP" "$SEL_ACC" "$SEL_CHR" "$SEL_DESC" "$BASE_ID" >> selected_reference.tsv
REF_NO=0
REF_TOTAL=${#SELECT[@]}
for R in "${SELECT[@]}"
do
    REF_NO=$((REF_NO+1))
    IFS='|' read -r ACC CHR DESC <<<"$R"
    progress "[REFERENCIA $REF_NO/$REF_TOTAL] $ACC — $DESC"
    RD="ref_${ACC}"
    download_ref "$ACC" "$CHR" "$RD"
    REF="$RD/$ACC.fasta"
    [[ -s "$RD/$ACC.homopolymer_mask.bed" ]] || python3 "$SCRIPT_DIR/make_homopolymer_mask.py" "$REF" "$HOMOPOLYMER_LEN" "$RD/$ACC.homopolymer_mask.bed"
    [[ -s "$RD/$ACC.repeat_mask.bed" ]] || bash "$SCRIPT_DIR/make_repeat_mask.sh" "$REF" 200 "$RD/$ACC.repeat_mask.bed"
    # Máscaras:
    #   - homopolímeros: regiones especialmente propensas a error ONT;
    #   - repeats: regiones repetitivas que pueden producir mapeos ambiguos;
    #   - prophage: regiones móviles/profágicas cuando el GFF permite detectarlas.
    # Las tres se fusionan en combined_mask.bed y se excluyen del core comparable.
    GFF="$(find "$RD" -maxdepth 1 \( -name '*.gff' -o -name '*.gff3' \) | head -1)"
    [[ -n "$GFF" ]] || GFF=none
    bash "$SCRIPT_DIR/make_prophage_mask.sh" "$GFF" "$RD/$ACC.prophage_mask.bed"
    cat "$RD/$ACC.homopolymer_mask.bed" "$RD/$ACC.repeat_mask.bed" "$RD/$ACC.prophage_mask.bed" | sort -k1,1 -k2,2n | bedtools merge -i - > "$RD/$ACC.combined_mask.bed"
    SNO=0
    STOTAL=${#IDX[@]}
    for i in "${IDX[@]}"
    do
        SNO=$((SNO+1))
        process_sample "${FINAL_IDS[$i]}" "${FINAL_FQ[$i]}" "$RD" "$REF" "$SNO" "$STOTAL"
        # Evidencia de metilación real: MM/ML en BAM o señal POD5/FAST5.
        # Si no existe, registra "not_available"; no infiere metilación.
        python3 "$SCRIPT_DIR/analyze_methylation.py" --sample "${FINAL_IDS[$i]}" --bam "$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.sorted.bam" --out "$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.methylation.tsv" ${SIGNAL_DIR:+--signal-dir "$SIGNAL_DIR"}
        # RAMA INDEPENDIENTE GATK3 UnifiedGenotyper (solo si se solicita).
        # No altera ni sustituye los VCF BCFtools/Clair3.
        if [[ "$ENABLE_GATK" == true ]]; then
            GDIR="$RD/${FINAL_IDS[$i]}/gatk"
            mkdir -p "$GDIR"
            GVCF="$GDIR/${FINAL_IDS[$i]}.gatk.vcf.gz"
            if [[ ! -s "$GVCF" ]]; then
                run_bg "GATK UnifiedGenotyper ${FINAL_IDS[$i]}" "$GDIR/unifiedgenotyper.log" \
                    python3 "$SCRIPT_DIR/run_gatk_validation.py" call \
                    --jar "$GATK_JAR" --reference "$REF" \
                    --bam "$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.sorted.bam" \
                    --output "$GVCF" --threads "$THREADS"
            fi
        fi
        if [[ "$ENABLE_CLAIR3" == true ]]
        then
            C3="$RD/${FINAL_IDS[$i]}/clair3"
            C3LOG="$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.clair3.log"
            C3STATUS="$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.clair3.status.tsv"
            if [[ -s "$C3/merge_output.vcf.gz" ]]
            then
                progress "SKIP Clair3 ${FINAL_IDS[$i]} (VCF existente)"
                printf 'sample\tstatus\tmodel\n%s\tOK_EXISTING\t%s\n' "${FINAL_IDS[$i]}" "${CLAIR3_MODEL_PATH:-auto}" > "$C3STATUS"
            else
                C3MODEL="$(resolve_clair3_model "${FINAL_FQ[$i]}" || true)"
                if [[ -z "$C3MODEL" && "$CLAIR3_MODEL" == auto ]]
                then
                    C3MODEL="$(choose_clair3_model_interactive "${FINAL_IDS[$i]}" || true)"
                fi
                if [[ -z "$C3MODEL" ]]
                then
                    progress "SKIP Clair3 ${FINAL_IDS[$i]}: sin modelo; BCFtools continúa"
                    printf 'sample\tstatus\tmodel\n%s\tSKIPPED_MODEL_UNDETERMINED\tNA\n' "${FINAL_IDS[$i]}" > "$C3STATUS"
                elif run_bg "Clair3 ${FINAL_IDS[$i]}" "$C3LOG" bash "$SCRIPT_DIR/run_clair3_bacterial.sh" "$RD/${FINAL_IDS[$i]}/${FINAL_IDS[$i]}.sorted.bam" "$REF" "$C3" "$C3MODEL" "$THREADS"
                then
                    [[ -s "$C3/merge_output.vcf.gz" ]] && printf 'sample\tstatus\tmodel\n%s\tOK\t%s\n' "${FINAL_IDS[$i]}" "$C3MODEL" > "$C3STATUS" || printf 'sample\tstatus\tmodel\n%s\tFAILED_NO_VCF\t%s\n' "${FINAL_IDS[$i]}" "$C3MODEL" > "$C3STATUS"
                else
                    rc=$?
                    progress "AVISO Clair3 ${FINAL_IDS[$i]}: fallo código=$rc; BCFtools continúa"
                    printf 'sample\tstatus\tmodel\n%s\tFAILED_%s\t%s\n' "${FINAL_IDS[$i]}" "$rc" "$C3MODEL" > "$C3STATUS"
                fi
            fi
        fi
    done
    mkdir -p "$RD/pairs"
    # Número de comparaciones únicas n(n-1)/2 dentro del grupo.
    PAIR_TOTAL=$(( ${#IDX[@]} * (${#IDX[@]}-1) / 2 ))
    PAIR_NO=0
    # Para cada par:
    # 1) intersección de las regiones callable de ambas muestras;
    # 2) sustracción de la máscara combinada;
    # 3) distancia SNP aplicando DP y AF;
    # 4) anotación de contextos susceptibles a artefactos ONT.
    for ((x=0;x<${#IDX[@]};x++))
    do
        for ((y=x+1;y<${#IDX[@]};y++))
        do
            PAIR_NO=$((PAIR_NO+1))
            ia="${IDX[$x]}"
            ib="${IDX[$y]}"
            A="${FINAL_IDS[$ia]}"
            B="${FINAL_IDS[$ib]}"
            progress "[PAR $PAIR_NO/$PAIR_TOTAL] $A vs $B | ref=$ACC"
            P="$RD/pairs/${A}_vs_${B}"
            bedtools intersect -a "$RD/$A/$A.callable.bed" -b "$RD/$B/$B.callable.bed" | bedtools subtract -a - -b "$RD/$ACC.combined_mask.bed" | sort -k1,1 -k2,2n | bedtools merge -i - > "$P.shared.bed"

            # RAMA 1 — BCFtools actual: NO se cambia.
            python3 "$SCRIPT_DIR/compute_snp_distance.py" "$A" "$RD/$A/$A.vcf.gz" "$B" "$RD/$B/$B.vcf.gz" "$P.shared.bed" "$REF" "$P.snp_distance.tsv" --min-dp "$MIN_DEPTH" --min-af "$MIN_AF" --details "$P.snp_details.tsv"
            python3 "$SCRIPT_DIR/analyze_ont_artifacts.py" "$P.snp_details.tsv" "$REF" "$P.snp_artifacts.tsv" --homopolymer-len "$HOMOPOLYMER_LEN" --species "$SP"

            # RAMA 2 — mismo BCFtools, suponiendo metilados motivos canónicos conocidos.
            # En auto sólo se aplican Dam/Dcm a E. coli; para otras especies no se
            # transfieren esos motivos sin evidencia/configuración específica.
            python3 "$SCRIPT_DIR/methylation_motif_sensitivity.py" "$P.snp_details.tsv" "$REF" "$P.bcftools_methylation_sensitivity.tsv" --species "$SP" --caller "BCFtools"

            IFS=$'\t' read -r aa bb bp snp rate dp af det rja rjb < <(tail -1 "$P.snp_distance.tsv")
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$A" "$B" "$SP" "$ACC" "$bp" "$snp" "$rate" "$dp" "$af" >> all_references_comparison.tsv

            # RAMA 5 — GATK3; distancia con regiones callable/máscaras idénticas.
            if [[ "$ENABLE_GATK" == true ]]; then
                GATKA="$RD/$A/gatk/$A.gatk.vcf.gz"
                GATKB="$RD/$B/gatk/$B.gatk.vcf.gz"
                python3 "$SCRIPT_DIR/compute_snp_distance.py" "$A" "$GATKA" "$B" "$GATKB" "$P.shared.bed" "$REF" "$P.gatk_snp_distance.tsv" --min-dp "$MIN_DEPTH" --min-af "$MIN_AF" --details "$P.gatk_snp_details.tsv"
                python3 "$SCRIPT_DIR/compare_gatk_bcftools.py" "$P.snp_details.tsv" "$P.gatk_snp_details.tsv" "$P.gatk_bcftools_concordance.tsv"
            fi

            # RAMAS 3 y 4 — Clair3 sobre EL MISMO BAM, referencia, callable y máscaras.
            C3A="$RD/$A/clair3/merge_output.vcf.gz"
            C3B="$RD/$B/clair3/merge_output.vcf.gz"
            if [[ -s "$C3A" && -s "$C3B" ]]
            then
                python3 "$SCRIPT_DIR/compute_clair3_snp_distance.py" "$A" "$C3A" "$B" "$C3B" "$P.shared.bed" "$REF" "$P.clair3_snp_distance.tsv" --details "$P.clair3_snp_details.tsv"
                python3 "$SCRIPT_DIR/methylation_motif_sensitivity.py" "$P.clair3_snp_details.tsv" "$REF" "$P.clair3_methylation_sensitivity.tsv" --species "$SP" --caller "Clair3"
                python3 "$SCRIPT_DIR/summarize_four_branches.py" --sample-a "$A" --sample-b "$B" --species "$SP" --reference "$ACC" --bcf-distance "$P.snp_distance.tsv" --bcf-methyl "$P.bcftools_methylation_sensitivity.tsv" --clair-distance "$P.clair3_snp_distance.tsv" --clair-methyl "$P.clair3_methylation_sensitivity.tsv" --out "$P.four_branch_comparison.tsv"
            else
                python3 "$SCRIPT_DIR/summarize_four_branches.py" --sample-a "$A" --sample-b "$B" --species "$SP" --reference "$ACC" --bcf-distance "$P.snp_distance.tsv" --bcf-methyl "$P.bcftools_methylation_sensitivity.tsv" --out "$P.four_branch_comparison.tsv"
            fi
        done
    done
done
done
# -----------------------------------------------------------------------------
# INTEGRACIÓN MULTIAISLADO E INFORME v2.3
# -----------------------------------------------------------------------------
cp all_references_comparison.tsv selected_reference_comparison.tsv
python3 "$SCRIPT_DIR/build_snp_matrix.py" selected_reference_comparison.tsv snp_distance_matrix.tsv || echo "AVISO: matriz SNP omitida" >&2
if [[ -s snp_distance_matrix.tsv ]]
then
    python3 "$SCRIPT_DIR/build_tree.py" snp_distance_matrix.tsv snp_tree.nwk || echo "AVISO: árbol omitido" >&2
fi
python3 "$SCRIPT_DIR/pipeline_summary.py" . pipeline_summary.json
python3 "$SCRIPT_DIR/render_report.py" pipeline_summary.json report_v3.html

# -----------------------------------------------------------------------------
# FINALIZACIÓN
# -----------------------------------------------------------------------------
TOTAL_ELAPSED=$(( $(date +%s) - PIPELINE_START ))
log "FIN | tiempo total $(fmt_elapsed "$TOTAL_ELAPSED")"
column -t all_references_comparison.tsv || cat all_references_comparison.tsv
echo "Nota: las ramas de metilación son análisis HIPOTÉTICOS por motivo; FASTQ no demuestra metilación. Clair3 usa el mismo BAM/referencia/callable/máscaras que BCFtools. No se aplica un umbral universal de clon/no clon."
