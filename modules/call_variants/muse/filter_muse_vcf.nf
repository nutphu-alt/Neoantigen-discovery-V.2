/*
 * Keep MuSE's PASS SNVs only (params.muse_filter), then bgzip and index.
 *
 * MuSE labels every record PASS or Tier1-Tier5; bcftools isec downstream ignores FILTER,
 * so this step is required. In -E mode the tiers are calls below ~1% estimated tumour
 * allele fraction (PASS only, matching the Mutect2 and
 * Strelka2 arms). -v snps keeps the arms symmetric; MuSE calls SNVs only anyway.
 * -f PASS rather than .,PASS: MuSE always sets FILTER.
 *
 * MuSE names its sample columns TUMOR / NORMAL; they are renamed to the real ids.
 * bcftools isec downstream requires every input to be bgzipped AND indexed.
 *
 * When params.target_bed is set, only calls inside the padded capture targets
 * are kept (-T targets.bed; 0-based BED). MuSE call has no region option, so this is where
 * MuSE gets the same regions as the other four callers.
 */
process filter_muse_vcf {

    tag "${sample_type}_${sample_id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/muse/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), val(normal_id), path(vcf)
    path(targets)           // [] or targets.bed (+ .gz/.tbi) from prepare_target_bed

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_vs_normal_muse_pass_snp.vcf.gz"), path("${sample_id}_vs_normal_muse_pass_snp.vcf.gz.csi")

    script:
    def target_arg = params.target_bed ? '-T targets.bed' : ''
    """
    printf 'TUMOR\\t%s\\nNORMAL\\t%s\\n' "${sample_id}" "${normal_id}" > sample_names.txt

    bcftools reheader -s sample_names.txt -o renamed.vcf ${vcf}

    bcftools sort -Ou renamed.vcf \\
      | bcftools view -f ${params.muse_filter} -v snps ${target_arg} -Oz \\
          -o ${sample_id}_vs_normal_muse_pass_snp.vcf.gz

    bcftools index ${sample_id}_vs_normal_muse_pass_snp.vcf.gz
    """

    stub:
    """
    touch ${sample_id}_vs_normal_muse_pass_snp.vcf.gz
    touch ${sample_id}_vs_normal_muse_pass_snp.vcf.gz.csi
    """
}
