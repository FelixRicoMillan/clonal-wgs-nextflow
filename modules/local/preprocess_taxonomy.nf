process PREPROCESS_TAXONOMY {
    tag "$sample_id"
    label 'taxonomia'
    // Los FASTQ limpios solo se copian a results/ si --publish_clean_fastq true
    publishDir "${params.outdir}/phase1", mode: 'copy', overwrite: true,
        saveAs: { fn -> (!params.publish_clean_fastq.toString().toBoolean() && (fn.endsWith('.fastq.gz') || fn.endsWith('.fq.gz'))) ? null : fn }

    input:
    tuple val(sample_id), val(species), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}.clean.fastq.gz"), path("${sample_id}.kraken2.report.txt"),
          path("${sample_id}.bracken.species.tsv"), path("${sample_id}.taxonomy.tsv"), path("${sample_id}.qc.tsv"),
          emit: taxonomy

    script:
    def helper = "${projectDir}/nextflow_scripts/nf_preprocess_taxonomy.py"
    def mmap   = params.kraken_memory_mapping.toString().toBoolean() ? '--kraken-memory-mapping' : ''
    """
    python '${helper}' \\
      --sample '${sample_id}' \\
      --species '${species}' \\
      --reads '${reads}' \\
      --threads ${task.cpus} ${mmap}
    """

    stub:
    """
    touch ${sample_id}.clean.fastq.gz ${sample_id}.kraken2.report.txt ${sample_id}.bracken.species.tsv \\
          ${sample_id}.taxonomy.tsv ${sample_id}.qc.tsv
    """
}
