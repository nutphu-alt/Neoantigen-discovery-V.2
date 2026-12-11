/*
 * Tumour-specific variants for ONE caller in ONE sample set.
 *
 * `bcftools isec -n+N -c none -w1`: a variant must be a PASS SNV in EVERY tumour sample
 * of the set. Run for two sample sets per caller:
 *
 *   rna_dna   all tumour samples, RNA and DNA   -> branches P1, P2, P3
 *   dna_only  the tumour DNA samples only       -> branches P4, P5, P6
 *
 * so 5 callers x 2 sets = 10 tasks.
 * main.nf passes the VCFs already sorted by sample id, so the command line -- and
 * the record `-w1` keeps (the first sample's) -- is the same on every run.
 *
 * All callers are paired, so there is no normal subtraction: all_tumor_<caller> is copied
 * to tumor_specific_<caller> unchanged.
 */
process intersect_variants {

    tag "${mode}_${caller}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/intersect/${mode}/${caller}" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(mode), val(caller), path(tumor_vcfs), path(tumor_idx)

    output:
    tuple val(mode), val(caller), path("tumor_specific_${caller}.vcf.gz"), path("tumor_specific_${caller}.vcf.gz.csi")

    script:
    /*
     * -n+N is DERIVED from the number of tumour samples in the set.
     *
     * The instanceof check is not defensive padding: when a `path` input
     * receives exactly one file, Nextflow hands over a Path rather than a
     * List, and .size() on a Path returns the file size in BYTES.
     *
     * One sample in the set (e.g. a patient with a single tumour DNA sample):
     * "in every sample" is that sample's own PASS set, so the VCF is copied.
     * bcftools isec is not used there because it expects two or more files.
     * Used with real tools by the HCC1143 run (one tumour DNA sample -> dna_only set).
     */
    def tumour_list = tumor_vcfs instanceof List ? tumor_vcfs : [tumor_vcfs]
    def n_tumour = tumour_list.size()
    def step1 = n_tumour > 1
        ? "bcftools isec -n+${n_tumour} -c none -w1 -Oz -o all_tumor_${caller}.vcf.gz ${tumour_list.join(' ')}"
        : "bcftools view -Oz -o all_tumor_${caller}.vcf.gz ${tumour_list[0]}"
    """
    # 1. variants called in ALL ${n_tumour} tumour sample(s) of the '${mode}' set
    ${step1}

    bcftools index all_tumor_${caller}.vcf.gz

    # 2. paired caller -- no normal subtraction
    cp all_tumor_${caller}.vcf.gz tumor_specific_${caller}.vcf.gz

    bcftools index tumor_specific_${caller}.vcf.gz
    """

    stub:
    """
    touch tumor_specific_${caller}.vcf.gz
    touch tumor_specific_${caller}.vcf.gz.csi
    """
}
