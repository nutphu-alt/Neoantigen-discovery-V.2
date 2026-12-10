/*
 * GC-content track for Sequenza (HUMAN samples only -- see main.nf), built
 * ONCE per reference and cached with storeDir, like prepare_reference.
 *
 * Staleness: the output name contains the FASTA's base name, so a RENAMED
 * reference rebuilds automatically. A FASTA REPLACED under the same name does
 * not -- delete <reference_cache>/sequenza/<genome_version> first.
 */
process sequenza_gc_wiggle {

    tag "gc_wiggle"
    label 'process_low'
    // per-tool switch -- cache bypassed for this run when force_rebuild_sequenza is true
    storeDir { params.force_rebuild_sequenza.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/sequenza/${params.genome_version}" }

    conda "${moduleDir}/sequenza_utils_env.yaml"

    input:
    path(reference)

    output:
    path("${reference.baseName}.gc50Base.wig.gz")

    script:
    """
    sequenza-utils gc_wiggle -w 50 --fasta ${reference} -o ${reference.baseName}.gc50Base.wig.gz
    """

    stub:
    """
    touch ${reference.baseName}.gc50Base.wig.gz
    """
}
