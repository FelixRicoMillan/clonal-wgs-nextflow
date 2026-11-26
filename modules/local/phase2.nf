// Un flag sin valor (--fixed_reference) llega como Boolean true: se trata como vacío.
def blank_if_flag(v) {
    return (v == null || v instanceof Boolean) ? '' : v.toString()
}

process PHASE2_CORE_SNP {
    tag 'cohort'
    label 'fase2'
    publishDir "${params.outdir}/phase2", mode: 'copy', overwrite: true
    input:
    tuple val(manifest_rows), path(reads_files)
    output:
    path('core_snp'), emit: results
    script:
    def fixed_ref      = blank_if_flag(params.fixed_reference)
    def fixed_ref_path = blank_if_flag(params.fixed_reference_path)
    def gatk_jar       = blank_if_flag(params.gatk_jar)
    // --clair3_model puede ser 'auto', un nombre de modelo instalado o una ruta (contiene '/').
    def c3_model       = blank_if_flag(params.clair3_model) ?: 'auto'
    def c3_model_path  = (c3_model != 'auto' && c3_model.contains('/')) ? c3_model : ''
    def payload = (0..<manifest_rows.size()).collect { i ->
        def row = manifest_rows[i]
        [row[0], "\$PWD/${reads_files[i]}", row[1]].join('\t')
    }.join('\n')
    """
    mkdir -p core_snp
    printf 'sample\\tfastq\\tspecies\\n' > phase2_manifest.tsv
    cat >> phase2_manifest.tsv <<MANIFEST_END
${payload}
MANIFEST_END
    THREADS=${task.cpus} MIN_DEPTH='${params.min_depth}' MIN_MAPQ='${params.min_mapq}' MIN_AF='${params.min_af}' AMBIGUOUS_MIN_AF='${params.ambiguous_min_af}' MASK_METHYLATION_MOTIFS='${params.mask_methylation_motifs}' PHASE2_READS='original_fastq' ENABLE_CLAIR3='${params.enable_clair3}' CLAIR3_MODEL='${c3_model}' CLAIR3_MODEL_PATH='${c3_model_path}' FIXED_REFERENCE='${fixed_ref}' FIXED_REFERENCE_PATH='${fixed_ref_path}' ENABLE_GATK='${params.enable_gatk}' GATK_JAR='${gatk_jar}' CLONAL_NONINTERACTIVE=1 bash '${projectDir}/bin/run_phase2_legacy.sh' phase2_manifest.tsv core_snp
    """

    stub:
    """
    mkdir -p core_snp
    """
}
