nextflow.enable.dsl = 2

include { PREPROCESS_TAXONOMY } from './modules/local/preprocess_taxonomy'
include { CHARACTERIZE_ISOLATE } from './modules/local/characterize'
include { PHASE2_CORE_SNP } from './modules/local/phase2'

workflow {
    if (!params.samplesheet) {
        error 'CLONAL WGS DSL2: indica --samplesheet con FASTQ o ensamblados.'
    }
    def samples = channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            assert row.sample && row.species : 'Faltan columnas sample o species'
            def fq = (row.fastq ?: '').toString().trim()
            def asm = (row.assembly ?: '').toString().trim()
            assert (fq && !asm) || (asm && !fq) : 'Cada fila requiere fastq O assembly'
            def source = file(fq ?: asm)
            assert source.exists() : "No existe el archivo: ${source}"
            tuple(row.sample.toString(), row.species.toString(), source, fq ? 'fastq' : 'assembly')
        }
    def fastqs = samples.filter { _sid, _sp, _source, kind -> kind == 'fastq' }
        .map { sid, sp, source, _kind -> tuple(sid, sp, source) }
    def assemblies = samples.filter { _sid, _sp, _source, kind -> kind == 'assembly' }
        .map { sid, sp, source, _kind -> tuple(sid, sp, source, source, 'assembly') }

    PREPROCESS_TAXONOMY(fastqs)
    def clean = PREPROCESS_TAXONOMY.out.taxonomy.map { sid, clean_fq, kraken, _bracken, _tax, _qc ->
        tuple(sid, clean_fq, kraken, 'fastq')
    }
    // Recover species from the original sample channel, keyed by sample ID.
    def species_by_id = samples.map { sid, sp, _source, _kind -> tuple(sid, sp) }
    def clean_with_species = clean.join(species_by_id).map { sid, fq, kraken, kind, sp ->
        tuple(sid, sp, fq, kraken, kind)
    }
    CHARACTERIZE_ISOLATE(clean_with_species.mix(assemblies))

    // Fase 2: utilizar los FASTQ originales y esperar a que se complete
    // la caracterización de cada muestra. No depender de publishDir ni del
    // campo kind emitido por CHARACTERIZE_ISOLATE.
    if (params.run_phase2.toString().toBoolean()) {
        def characterized_ids = CHARACTERIZE_ISOLATE.out.characterized
            .map { sid, sp, _result, _work, _reads, _kind -> tuple(sid, sp) }

        def original_fastqs = samples
            .filter { _sid, _sp, _source, kind -> kind == 'fastq' }
            .map { sid, sp, source, _kind -> tuple(sid, sp, source) }

        // toList() conserva cada tupla como una fila; collect() la aplana por defecto.
        def phase2_inputs = original_fastqs
            .join(characterized_ids)
            .toList()
            .map { rows ->
                if (rows.size() < 2) {
                    error "Fase 2 solicitada: solo ${rows.size()} FASTQ caracterizados llegaron a PHASE2_CORE_SNP (mínimo 2)."
                }
                def species = rows.collect { r -> r[1] }.unique()
                if (species.size() != 1) {
                    error "Fase 2 requiere una sola especie; recibidas: ${species.join(', ')}"
                }
                def ordered = rows.sort { a, b -> a[0] <=> b[0] }
                log.info "FASE 2: preparando ${ordered.size()} FASTQ de ${species[0]}: ${ordered.collect { r -> r[0] }.join(', ')}"
                tuple(ordered.collect { r -> [r[0], r[1]] }, ordered.collect { r -> r[2] })
            }
        PHASE2_CORE_SNP(phase2_inputs)
    }
}
