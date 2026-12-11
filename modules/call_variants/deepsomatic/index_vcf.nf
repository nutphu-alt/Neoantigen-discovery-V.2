/*
 * Keep DeepSomatic's somatic calls only, then index.
 *
 * DeepSomatic writes every candidate site and labels it in FILTER:
 *   PASS (somatic) | GERMLINE | RefCall | LowQual | NoCall
 * bcftools isec downstream ignores FILTER, so without this step RefCall and
 * GERMLINE records would count as "called". -v snps mirrors the Mutect2 arm's
 * SelectVariants --select-type-to-include SNP.
 *
 * `.,PASS` rather than `PASS` also keeps records whose FILTER is "." (unfiltered).
 *
 * Separate from deepsomatic_call because the google/deepsomatic image has no
 * bcftools. bcftools isec downstream requires every input to be bgzipped AND
 * indexed, so this step is mandatory, not optional.
 */
process index_deepsomatic_vcf {

    tag "${sample_type}_${sample_id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/deepsomatic/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(vcf)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz"), path("${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz.csi")

    script:
    """
    bcftools view -f .,PASS -v snps -Oz \
        -o ${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz \
        ${vcf}

    bcftools index ${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz
    """

    stub:
    """
    touch ${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz
    touch ${sample_id}_vs_normal_deepsomatic_pass_snp.vcf.gz.csi
    """
}
