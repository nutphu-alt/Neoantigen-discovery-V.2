/*
 * GATK SplitNCigarReads -- RNA branch only.
 *
 * Required because the pipeline calls variants on RNA as well as DNA. STAR produces spliced alignments whose CIGAR strings
 * contain N operators; GATK's variant callers cannot handle these and must
 * have the reads split at the junctions first.
 *
 * Runs between remove_duplicate and BQSR.
 */
process split_n_cigar {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'
    // FASTQ/BAM copies are published only with publish_intermediates = true (saves disk space)
    publishDir { "${params.outdir}/mode_${params.mode}/split_n_cigar/${sample_type}" }, mode: 'copy', enabled: params.publish_intermediates.toString().toBoolean()

    conda "${moduleDir}/gatk_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(bam), path(bai)
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_splitncigar.bam"), path("${sample_id}_splitncigar.bam.bai")

    script:
    // Java heap from task.memory (85 %), so concurrent JVMs cannot take 1/4 of the machine each
    def xmx = task.memory ? "-Xmx${Math.max(1024L, (task.memory.toMega() * 0.85) as long)}m" : ''
    """
    gatk --java-options "${xmx}" SplitNCigarReads \
        -R ${reference} \
        -I ${bam} \
        -O ${sample_id}_splitncigar.bam

    samtools index ${sample_id}_splitncigar.bam
    """

    stub:
    """
    touch ${sample_id}_splitncigar.bam
    touch ${sample_id}_splitncigar.bam.bai
    """
}
