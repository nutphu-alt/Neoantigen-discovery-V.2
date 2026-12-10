// Module to Build Reference Index for BWA Aligner
process bwa_index {

    tag "bwa_build_index"
    label 'process_medium'

    /*
     * Permanent cache -- built once, skipped on every later run.
     * To use an index you built yourself, place the five bwa sidecar files at
     *   ${params.reference_cache}/bwa/${params.genome_version}/
     * and this process will be skipped automatically.
     */
    // per-tool switch -- cache bypassed for this run when force_rebuild_bwa is true
    storeDir { params.force_rebuild_bwa.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/bwa/${params.genome_version}" }

    conda "${moduleDir}/bwa_env.yaml"

    input:
    path(reference)

    /*
     * `bwa index ref.fa` writes ref.fa.{amb,ann,bwt,pac,sa} NEXT TO the fasta
     * and never creates a directory, so the previous output path("bwa_index")
     * could not be collected.
     *
     * Only the sidecars are emitted; main.nf pairs them with the reference so
     * the multi-gigabyte FASTA is not copied into the cache. bwa mem needs the
     * fasta PREFIX, and Nextflow stages the whole tuple into the task dir, so
     * the prefix and its sidecars end up side by side as bwa requires.
     */
    output:
    path("${reference}.*")

    script:
    """
    bwa index ${reference}
    """

    stub:
    """
    touch ${reference}.amb ${reference}.ann ${reference}.bwt ${reference}.pac ${reference}.sa
    """
}
