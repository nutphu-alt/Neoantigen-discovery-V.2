/*
 * MuSE gets the RNA tumour BEFORE
 * SplitNCigarReads.
 *
 * GATK 4.6.2.0 SplitNCigarReads soft-clips everything outside each exon piece and marks
 * every piece after the first as SUPPLEMENTARY (checked in the GATK source). MuSE drops
 * supplementary reads and reads >= 30% soft-clipped, so on the split BAM it would lose
 * most junction-spanning coverage. MuSE's own pileup handles N (intron) CIGARs correctly
 * (checked in the MuSE 2.1.2 source), so it takes the unsplit BAM instead.
 *
 * The unsplit deduplicated STAR BAM is recalibrated with the table BQSR already learned
 * for this sample (on the split reads), so tumour and normal share one quality scale.
 * The covariates (read group, reported quality, cycle, context) do not depend on splicing.
 *
 * --disable-read-filter WellformedReadFilter is REQUIRED: that default filter contains
 * CigarContainsNoNOperator, so ApplyBQSR would otherwise silently DROP every spliced read.
 * The read-count check below makes any loss fatal instead of silent.
 *
 * Mutect2, Strelka2 and read_support keep using the split BAM.
 */
process apply_bqsr_rna {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'
    // FASTQ/BAM copies are published only with publish_intermediates = true (saves disk space)
    publishDir { "${params.outdir}/mode_${params.mode}/BQSR_unsplit/${sample_type}" }, mode: 'copy', enabled: params.publish_intermediates.toString().toBoolean()

    conda "${moduleDir}/../../base_score_recalibration/gatk_env.yaml"   // same env as BQSR -- no new environment

    input:
    tuple val(sample_type), val(sample_id), path(bam), path(bai), path(recal_table)
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_unsplit_recalibrated.bam"), path("${sample_id}_unsplit_recalibrated.bam.bai")

    script:
    // Java heap from task.memory (85 %), so concurrent JVMs cannot take 1/4 of the machine each
    def xmx = task.memory ? "-Xmx${Math.max(1024L, (task.memory.toMega() * 0.85) as long)}m" : ''
    """
    # Same read-group normalisation as BQSR.nf, so the table's read group matches exactly
    picard ${xmx} AddOrReplaceReadGroups \\
        -I ${bam} \\
        -O ${sample_id}_addreadgroup.bam \\
        --RGID ${sample_id} \\
        --RGSM ${sample_id} \\
        ${params.addorreplacereadgroup}

    samtools index -@ ${task.cpus} ${sample_id}_addreadgroup.bam

    gatk --java-options "${xmx}" ApplyBQSR \\
        -I ${sample_id}_addreadgroup.bam \\
        -R ${reference} \\
        --bqsr-recal-file ${recal_table} \\
        --disable-read-filter WellformedReadFilter \\
        -O ${sample_id}_unsplit_recalibrated.bam

    samtools index -@ ${task.cpus} ${sample_id}_unsplit_recalibrated.bam

    # Every read must survive: a drop here almost always means spliced reads were filtered
    n_in=\$(samtools view -c ${sample_id}_addreadgroup.bam)
    n_out=\$(samtools view -c ${sample_id}_unsplit_recalibrated.bam)
    if [ "\$n_in" -ne "\$n_out" ]; then
        echo "ERROR: ApplyBQSR dropped reads (\$n_in in, \$n_out out) -- spliced (N CIGAR) reads filtered?" >&2
        exit 1
    fi
    echo "apply_bqsr_rna: \$n_out of \$n_in reads written"

    # the read-group copy is not an output -- free its space now
    rm -f ${sample_id}_addreadgroup.bam ${sample_id}_addreadgroup.bam.bai
    """

    stub:
    """
    touch ${sample_id}_unsplit_recalibrated.bam
    touch ${sample_id}_unsplit_recalibrated.bam.bai
    """
}
