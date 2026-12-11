// Module to Call Somatic SNVs Using Strelka2 -- tumour (RNA or DNA) vs pooled matched normal
process strelka_somatic {

    tag "${sample_type}_${tumor_id}_vs_normal"
    label 'process_medium'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/strelka/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/strelka_env.yaml"

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    path(targets)           // [] or targets.bed (+ .gz/.tbi) from prepare_target_bed

    output:
    tuple val(sample_type), val(tumor_id), path("${tumor_id}_vs_normal_strelka_snvs.vcf.gz")

    script:
    /*
     * Paired mode.
     * Strelka takes ONE --normalBam and ignores read groups, so it uses the
     * pooled normal from merge_normal_bams, like NeuSomatic.
     *
     * Only somatic.snvs.vcf.gz is kept: the pipeline is SNP-only, so
     * somatic.indels.vcf.gz and Manta indel candidates are not used.
     *
     * NOTE: RNA tumours are off-label -- Strelka's somatic
     * workflow has no RNA support. --exome (in params.strelka) also disables
     * the high-depth filters, which would otherwise remove highly expressed genes.
     *
     * Strelka 2.9.10 is the final release (repository archived 2026-04-20).
     *
     * --callRegions = the padded capture targets (bgzipped + tabix) when
     * params.target_bed is set; whole genome otherwise.
     */
    def regions_arg = params.target_bed ? '--callRegions targets.bed.gz' : ''
    """
    configureStrelkaSomaticWorkflow.py \
        --tumorBam ${tumor_bam} \
        --normalBam ${normal_bam} \
        --referenceFasta ${reference} \
        ${params.strelka} \
        ${regions_arg} \
        --runDir strelka_run

    strelka_run/runWorkflow.py -m local -j ${task.cpus}

    cp strelka_run/results/variants/somatic.snvs.vcf.gz ${tumor_id}_vs_normal_strelka_snvs.vcf.gz
    """

    stub:
    """
    touch ${tumor_id}_vs_normal_strelka_snvs.vcf.gz
    """
}
