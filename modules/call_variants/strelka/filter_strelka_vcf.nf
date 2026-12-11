/*
 * Keep Strelka's somatic PASS SNVs only, then index.
 *
 * Strelka labels non-somatic or low-confidence sites in FILTER (e.g. LowEVS,
 * LowDepth); bcftools isec downstream ignores FILTER, so this step is
 * required. Same filter as filter_neusomatic_vcf. Strelka's VCF has
 * NORMAL/TUMOR sample columns and no GT -- fine for isec and VEP.
 *
 * bcftools_env.yaml here is byte-identical to the other bcftools envs, so conda
 * builds it once -- no new environment.
 */
process filter_strelka_vcf {

    tag "${sample_type}_${sample_id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/strelka/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(vcf)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_vs_normal_strelka_pass_snp.vcf.gz"), path("${sample_id}_vs_normal_strelka_pass_snp.vcf.gz.csi")

    script:
    """
    bcftools view -f .,PASS -v snps -Oz \
        -o ${sample_id}_vs_normal_strelka_pass_snp.vcf.gz \
        ${vcf}

    bcftools index ${sample_id}_vs_normal_strelka_pass_snp.vcf.gz
    """

    stub:
    """
    touch ${sample_id}_vs_normal_strelka_pass_snp.vcf.gz
    touch ${sample_id}_vs_normal_strelka_pass_snp.vcf.gz.csi
    """
}
