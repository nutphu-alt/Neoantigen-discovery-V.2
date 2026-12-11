// Module to Remove Duplicate Reads from Bam File
process remove_duplicate {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'
    // the BAM is published only with publish_intermediates = true (saves disk space); metrics always
    publishDir { "${params.outdir}/mode_${params.mode}/deduplicated_bams/${sample_type}" }, mode: 'copy', pattern: '*.{bam,bai}', enabled: params.publish_intermediates.toString().toBoolean()
    publishDir { "${params.outdir}/mode_${params.mode}/deduplicated_bams/${sample_type}" }, mode: 'copy', pattern: '*_dedup_metrics.txt'

    conda "${moduleDir}/picard_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_deduplicated.bam"), path("${sample_id}_deduplicated.bam.bai"), emit: bam
    tuple val(sample_type), val(sample_id), path("${sample_id}_dedup_metrics.txt"), emit: metrics

    script:
    /*
     * Picard argument syntax, unified on the modern (Barclay) style.
     * The previous script mixed three styles in one command --
     *   -I=${bam}            (not valid in either style)
     *   ASSUME_SORTED=true   (legacy)
     *   --REMOVE_DUPLICATES  (Barclay, via params.markduplicate)
     * and Picard rejects mixed syntax outright.
     *
     * params.markduplicate now supplies --REMOVE_DUPLICATES and --ASSUME_SORTED.
     */
    // Java heap from task.memory (85 %), so concurrent JVMs cannot take 1/4 of the machine each
    def xmx = task.memory ? "-Xmx${Math.max(1024L, (task.memory.toMega() * 0.85) as long)}m" : ''
    """
    picard ${xmx} MarkDuplicates \
        ${params.markduplicate} \
        -I ${bam} \
        -O ${sample_id}_deduplicated.bam \
        -M ${sample_id}_dedup_metrics.txt

    samtools index -@ ${task.cpus} ${sample_id}_deduplicated.bam
    """

    stub:
    """
    touch ${sample_id}_deduplicated.bam
    touch ${sample_id}_deduplicated.bam.bai
    touch ${sample_id}_dedup_metrics.txt
    """
}
