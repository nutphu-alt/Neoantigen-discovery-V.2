// Module to Calculate And Apply Base Quality Score Recalibration (BQSR)
process BQSR {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'
    // the BAM is published only with publish_intermediates = true (saves disk space); the table always
    publishDir { "${params.outdir}/mode_${params.mode}/BQSR/${sample_type}" }, mode: 'copy', pattern: '*.{bam,bai}', enabled: params.publish_intermediates.toString().toBoolean()
    publishDir { "${params.outdir}/mode_${params.mode}/BQSR/${sample_type}" }, mode: 'copy', pattern: '*_BQSR.table'

    conda "${moduleDir}/gatk_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(bam), path(bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    tuple path(known_snps),   path(known_snps_idx)
    tuple path(known_indels), path(known_indels_idx)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_BQSR.table"), emit: table
    tuple val(sample_type), val(sample_id), path("${sample_id}_recalibrated.bam"), path("${sample_id}_recalibrated.bam.bai"), emit: recalibrated_bam

    script:
    /*
     * Notes:
     *   - the reference .fai/.dict and the known-sites indices are now built
     *     once by prepare_reference and staged in, instead of being rebuilt
     *     inside every one of the 6 per-sample tasks
     *   - `--bqsr` is not a valid ApplyBQSR option; the long form is
     *     --bqsr-recal-file. The old command would have aborted on an
     *     unrecognised argument.
     *   - AddOrReplaceReadGroups switched to Barclay syntax to match
     *     params.addorreplacereadgroup
     */
    // Java heap from task.memory (85 %), so concurrent JVMs cannot take 1/4 of the machine each
    def xmx = task.memory ? "-Xmx${Math.max(1024L, (task.memory.toMega() * 0.85) as long)}m" : ''
    """
    # Normalise the read group (the aligners already set one; this guarantees
    # RGSM == sample_id, which Mutect2 relies on to identify the sample)
    picard ${xmx} AddOrReplaceReadGroups \
        -I ${bam} \
        -O ${sample_id}_addreadgroup.bam \
        --RGID ${sample_id} \
        --RGSM ${sample_id} \
        ${params.addorreplacereadgroup}

    samtools index -@ ${task.cpus} ${sample_id}_addreadgroup.bam

    gatk --java-options "${xmx}" BaseRecalibrator \
        -I ${sample_id}_addreadgroup.bam \
        -R ${reference} \
        --known-sites ${known_snps} \
        --known-sites ${known_indels} \
        -O ${sample_id}_BQSR.table

    gatk --java-options "${xmx}" ApplyBQSR \
        -I ${sample_id}_addreadgroup.bam \
        -R ${reference} \
        --bqsr-recal-file ${sample_id}_BQSR.table \
        -O ${sample_id}_recalibrated.bam

    samtools index -@ ${task.cpus} ${sample_id}_recalibrated.bam

    # the read-group copy is not an output -- free its space now (a full BAM per sample)
    rm -f ${sample_id}_addreadgroup.bam ${sample_id}_addreadgroup.bam.bai
    """

    stub:
    """
    touch ${sample_id}_BQSR.table
    touch ${sample_id}_recalibrated.bam
    touch ${sample_id}_recalibrated.bam.bai
    """
}
