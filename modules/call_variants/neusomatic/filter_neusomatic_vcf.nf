/*
 * Keep NeuSomatic's somatic PASS SNVs only, then bgzip and index.
 *
 * NeuSomatic writes every scored candidate and labels it in FILTER:
 *   PASS (SCORE >= 0.7) | LowQual (0.4 - 0.7) | REJECT (< 0.4)
 * bcftools isec downstream ignores FILTER, so this step is required -- the same
 * reason as filter_strelka_vcf. -v snps keeps the pipeline SNP-only, like the
 * other two arms.
 *
 * Also repairs the raw file for bcftools:
 *   - NeuSomatic writes no ##contig lines -> added from the reference .fai
 *   - its single sample column is called "SAMPLE" -> renamed to the tumour id
 *   - plain text -> sorted, bgzipped, indexed (isec needs indexed inputs)
 * `-f PASS`, not `.,PASS`: NeuSomatic always sets FILTER.
 */
process filter_neusomatic_vcf {

    tag "${sample_type}_${sample_id}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/neusomatic/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(vcf)
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz"), path("${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz.csi")

    script:
    """
    echo "${sample_id}" > sample_name.txt

    bcftools reheader --fai ${reference_fai} --samples sample_name.txt -o with_contigs.vcf ${vcf}

    bcftools sort -Ou with_contigs.vcf \\
      | bcftools view -f PASS -v snps -Oz \\
            -o ${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz

    bcftools index ${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz
    """

    stub:
    """
    touch ${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz
    touch ${sample_id}_vs_normal_neusomatic_pass_snp.vcf.gz.csi
    """
}
