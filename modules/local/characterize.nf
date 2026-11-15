process CHARACTERIZE_ISOLATE {
    tag "$sample_id"
    label 'caracterizacion'
    // Evita copiar a results/ los FASTQ que este proceso solo reenvia
    publishDir "${params.outdir}/characterization", mode: 'copy', overwrite: true,
        saveAs: { fn -> (!params.publish_clean_fastq.toString().toBoolean() && (fn.endsWith('.fastq.gz') || fn.endsWith('.fq.gz'))) ? null : fn }

    input:
    tuple val(sample_id), val(species), path(reads), path(kraken_report), val(kind)

    output:
    tuple val(sample_id), val(species), path("${sample_id}.characterization.tsv"), path("${sample_id}.characterization"), path(reads), val(kind), emit: characterized

    script:
    def scriptPath = "${projectDir}/bin/characterize_isolate.py"
    def inputFlag  = kind == 'assembly' ? '--assembly' : '--reads'
    def krakenFlag = kind == 'assembly' ? '' : "--kraken-report '${kraken_report}'"
    """
    python '${scriptPath}' --sample '${sample_id}' --species '${species}' ${inputFlag} '${reads}' ${krakenFlag} --out '${sample_id}.characterization.tsv' --threads ${task.cpus} --ont-generation '${params.ont_generation}' --typing-mode '${params.typing_mode}'
    """

    stub:
    """
    touch ${sample_id}.characterization.tsv
    mkdir -p ${sample_id}.characterization
    """
}
