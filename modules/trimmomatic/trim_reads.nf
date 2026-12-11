// module to Trim Reads
process trim_reads {

    tag "${sample_type}_${sample_id}"
    // FASTQ/BAM copies are published only with publish_intermediates = true (saves disk space)
    publishDir { "${params.outdir}/mode_${params.mode}/trimmed_reads/${sample_type}" }, mode: 'copy', enabled: params.publish_intermediates.toString().toBoolean()

    conda "${moduleDir}/trimmomatic_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(reads)
    path(adapters)

    /*
     * Emits THREE elements, not four: both paired FASTQs are matched by one
     * glob, so downstream consumers can destructure (type, id, reads) and
     * index reads[0] / reads[1] exactly as they do for the raw input channel.
     *
     * The previous 4-element tuple was the blocking bug for modes 2 and 3 --
     * fastqc_trimmed_reads and the three trim.filter{} closures all expect 3.
     *
     * The ${sample_type}/ path prefix was also removed: the script never
     * created that directory, so the output could never be collected.
     * Per-type grouping now happens in publishDir above.
     *
     * Unpaired reads are produced but intentionally not emitted -- nothing
     * downstream uses them. They are still visible in the task work directory.
     */
    output:
    tuple val(sample_type), val(sample_id), path("trimmed_${sample_id}_{1,2}_paired.fastq.gz"), emit: reads
    path("${sample_id}_trimmomatic.log"),                                                       emit: log    // read for MultiQC (mode 3)

    script:
    """
    trimmomatic ${params.trimmomatic} -threads ${task.cpus} \
        ${reads[0]} ${reads[1]} \
        trimmed_${sample_id}_1_paired.fastq.gz \
        trimmed_${sample_id}_1_unpaired.fastq.gz \
        trimmed_${sample_id}_2_paired.fastq.gz \
        trimmed_${sample_id}_2_unpaired.fastq.gz \
        ILLUMINACLIP:${adapters}:${params.trimmomatic_clip} \
        ${params.trimmomatic_qual} \
        2> ${sample_id}_trimmomatic.log || { cat ${sample_id}_trimmomatic.log >&2; exit 1; }
    """

    stub:
    """
    touch trimmed_${sample_id}_1_paired.fastq.gz
    touch trimmed_${sample_id}_2_paired.fastq.gz
    touch ${sample_id}_trimmomatic.log
    """
}
