// Module to Align Reads to Reference Genome Using BWA
process bwa_align_reads {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'
    // FASTQ/BAM copies are published only with publish_intermediates = true (saves disk space)
    publishDir { "${params.outdir}/mode_${params.mode}/aligned_bams/${sample_type}" }, mode: 'copy', enabled: params.publish_intermediates.toString().toBoolean()

    conda "${moduleDir}/bwa_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(reads)
    tuple path(reference), path(bwa_index_files)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_sorted.bam"), path("${sample_id}_sorted.bam.bai")

    script:
    /*
     * bwa mem takes the fasta PREFIX. The previous code passed
     * ${bwa_index_files}, which Nextflow renders as a space-separated list of
     * all five index files, so bwa received garbage as its index argument and
     * the read files as extra positional arguments.
     *
     * -R adds the read group here, at alignment time, which is where it
     * belongs. BQSR still runs AddOrReplaceReadGroups as a safety net.
     */
    // -K 10000000 = bwa's own batch size with 1 thread. Without -K the batch grows with -t
    // and the per-batch insert-size estimate changes, so the alignment would depend on the thread count.
    /*
     * Disk space: bwa streams straight into samtools sort, so no .sam or unsorted .bam is
     * written to the work dir. -K fixes bwa's batches, so the alignments do not change.
     * bwa and sort run AT THE SAME TIME, so sort gets 40 % of task.memory over
     * sort_threads threads (bwa's human index takes ~6 GB of the rest); it spills to sort_tmp/.
     * pipefail: a bwa failure must fail the task, not leave a truncated BAM.
     */
    def sort_threads = Math.max(1, (task.cpus as int).intdiv(4))
    def sort_mem     = task.memory ? Math.max(768L, (task.memory.toMega() * 0.4 / sort_threads) as long) : 768L
    """
    set -o pipefail
    mkdir -p sort_tmp

    bwa mem \
        -t ${task.cpus} \
        -K 10000000 \
        -R '@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:ILLUMINA\\tLB:${sample_id}\\tPU:unit1' \
        ${reference} \
        ${reads[0]} ${reads[1]} \
    | samtools sort -@ ${sort_threads} -m ${sort_mem}M -T sort_tmp/${sample_id} \
        -o ${sample_id}_sorted.bam -

    rm -rf sort_tmp
    samtools index -@ ${task.cpus} ${sample_id}_sorted.bam
    """

    stub:
    """
    touch ${sample_id}_sorted.bam
    touch ${sample_id}_sorted.bam.bai
    """
}
