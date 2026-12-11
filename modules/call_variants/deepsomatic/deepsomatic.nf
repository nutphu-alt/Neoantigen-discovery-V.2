// Module to Call Somatic Variants Using DeepSomatic -- tumour (RNA or DNA) vs pooled matched normal
process deepsomatic_call {

    tag "${sample_type}_${tumor_id}_vs_normal"
    label 'process_high'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/deepsomatic/${sample_type}" }, mode: 'copy'

    container 'google/deepsomatic:1.10.0'

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    path(targets)           // [] or targets.bed (+ .gz/.tbi) from prepare_target_bed

    /*
     * Emits the raw bgzipped VCF only. PASS/SNP filtering and indexing happen
     * in index_deepsomatic_vcf, because google/deepsomatic ships no bcftools.
     * "_vs_normal_" in the name keeps old tumour-only outputs from being reused.
     */
    output:
    tuple val(sample_type), val(tumor_id), path("${tumor_id}_vs_normal_deepsomatic.vcf.gz")

    script:
    /*
     * Paired mode.
     * The normal is the pooled normal from merge_normal_bams.
     *
     * --num_shards comes from task.cpus; --model_type from
     * params.deepsomatic_model: WES for exome, WGS for whole genome. The
     * *_TUMOR_ONLY models are for runs WITHOUT --reads_normal.
     *
     * NOTE: RNA tumours go through a DNA model too. DeepSomatic has no RNA
     * model, so this is off-label.
     *
     * --regions = the padded capture targets when params.target_bed is set.
     */
    def regions_arg = params.target_bed ? '--regions=targets.bed' : ''
    """
    run_deepsomatic \
        --model_type=${params.deepsomatic_model} \
        ${params.deepsomatic} \
        ${regions_arg} \
        --num_shards=${task.cpus} \
        --ref=${reference} \
        --reads_tumor=${tumor_bam} \
        --reads_normal=${normal_bam} \
        --sample_name_tumor="${tumor_id}" \
        --sample_name_normal="${normal_id}" \
        --output_vcf=${tumor_id}_vs_normal_deepsomatic.vcf.gz
    """

    stub:
    """
    touch ${tumor_id}_vs_normal_deepsomatic.vcf.gz
    """
}
