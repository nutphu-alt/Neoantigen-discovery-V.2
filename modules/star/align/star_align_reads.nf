// Module to Align Reads to Reference Genome Using Star
process star_align_reads {

    tag "${sample_type}_${sample_id}"
    label 'process_high'
    // FASTQ/BAM copies are published only with publish_intermediates = true (saves disk space)
    publishDir { "${params.outdir}/mode_${params.mode}/aligned_bams/${sample_type}" }, mode: 'copy', enabled: params.publish_intermediates.toString().toBoolean()

    conda "${moduleDir}/star_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(reads)
    path(star_index_files)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_sorted.bam"), path("${sample_id}_sorted.bam.bai")

    script:
    /*
     * --outSAMmapqUnique 60 is ESSENTIAL here, not cosmetic.
     * STAR assigns MAPQ 255 to uniquely mapped reads. In the SAM spec 255 means
     * "mapping quality unavailable", and GATK discards such reads. Since this
     * pipeline calls variants on RNA, leaving the default
     * means the entire RNA arm produces zero variants -- silently, with no
     * error anywhere.
     *
     * --readFilesCommand zcat is added only for gzipped FASTQ, so uncompressed
     * input also works. Do not put it in params.star as well -- a duplicated
     * STAR parameter is a fatal error.
     *
     * STAR writes an UNSORTED BAM (<prefix>Aligned.out.bam) and samtools sort
     * coordinate-sorts it: STAR's in-memory sort can need more RAM than is left beside the
     * ~30 GB genome. samtools sort spills to temporary files in the work dir, so
     * its memory is bounded (-m per thread, ~70 % of task.memory in total; the genome is
     * already unloaded when it runs).
     */
    def read_files_cmd = reads[0].name.endsWith('.gz') ? '--readFilesCommand zcat' : ''
    def sort_mem_mb    = task.memory ? Math.max(768L, ((task.memory.toMega() * 0.7) / task.cpus) as long) : 768L
    """
    STAR --runMode alignReads \
        --runThreadN ${task.cpus} \
        --genomeDir ${star_index_files} \
        --readFilesIn ${reads[0]} ${reads[1]} \
        ${read_files_cmd} \
        --outSAMtype BAM Unsorted \
        --outSAMmapqUnique 60 \
        --outSAMattrRGline ID:${sample_id} SM:${sample_id} PL:ILLUMINA LB:${sample_id} PU:unit1 \
        --outFileNamePrefix ${sample_id}_ \
        ${params.star}

    mkdir -p sort_tmp
    samtools sort -@ ${task.cpus} -m ${sort_mem_mb}M -T sort_tmp/${sample_id} \
        -o ${sample_id}_sorted.bam ${sample_id}_Aligned.out.bam
    rm -rf sort_tmp ${sample_id}_Aligned.out.bam

    samtools index -@ ${task.cpus} ${sample_id}_sorted.bam
    """

    stub:
    """
    touch ${sample_id}_sorted.bam
    touch ${sample_id}_sorted.bam.bai
    """
}
