// Module to Call Somatic Variants Using GATK Mutect2 -- tumour (RNA or DNA) vs matched normal DNA
process gatk_mutect2 {

    tag "${sample_type}_${tumor_id}_vs_normal"
    label 'process_medium'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/gatk/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/gatk_env.yaml"

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_ids), path(normal_bams), path(normal_bais)
    tuple path(reference), path(reference_fai), path(reference_dict)
    path(m2_resources)      // [] or germline resource / panel of normals with their .tbi
    path(targets)           // [] or targets.bed (+ .gz/.tbi) from prepare_target_bed

    /*
     * Output names contain "_vs_normal_" to mark paired (tumour vs normal) calls.
     */
    output:
    tuple val(sample_type), val(tumor_id), path("${tumor_id}_vs_normal_mutect2_snp.vcf.gz"), path("${tumor_id}_vs_normal_mutect2_snp.vcf.gz.csi"), emit: vcf
    path("${tumor_id}_vs_normal_filtering_stats.tsv"), emit: stats

    script:
    /*
     * Paired mode.
     * EVERY normal BAM is passed with -I and each normal's read-group SM
     * (= sample_id, set by BQSR) is named with -normal. All normal replicates
     * go to every tumour (one subject), so Mutect2 runs
     * once per tumour sample.
     */
    def normal_bam_list = normal_bams instanceof List ? normal_bams : [normal_bams]
    def normal_id_list  = normal_ids  instanceof List ? normal_ids  : [normal_ids]
    def normal_inputs   = normal_bam_list.collect { b -> "-I ${b}" }.join(' ')
    def normal_names    = normal_id_list.collect  { n -> "-normal ${n}" }.join(' ')

    def is_rna          = sample_type == 'tumor_rna'
    def m2_extra        = is_rna ? params.gatk_mutect2_rna : params.gatk_mutect2_dna
    def filter_extra    = is_rna ? params.gatk_filter_rna  : params.gatk_filter_dna

    /*
     * Read-orientation (F1R2) artefact model -- DNA pairs only.
     * In a stranded RNA library all reads of a gene share one orientation,
     * so REF and ALT are both one-sided and the model would mis-learn.
     */
    def f1r2_out        = is_rna ? '' : "--f1r2-tar-gz ${tumor_id}_f1r2.tar.gz"
    def heap_gb         = Math.max(1, (task.memory.toGiga() as int) - 2)

    // same heap as the other GATK steps (Java's default is 1/4 of the RAM)
    def learn_ob        = is_rna ? '' : "gatk --java-options \"-Xmx${heap_gb}g\" LearnReadOrientationModel -I ${tumor_id}_f1r2.tar.gz -O ${tumor_id}_read_orientation_model.tar.gz"
    def ob_priors       = is_rna ? '' : "--ob-priors ${tumor_id}_read_orientation_model.tar.gz"

    /*
     * GATK best-practice somatic resources and exome targets, each
     * OFF when its param is null (mouse: no gnomAD / PoN exists for inbred strains).
     *   --germline-resource  population allele frequencies (af-only gnomAD): germline sites
     *                        missed by the normals get a low somatic prior -> FilterMutectCalls
     *                        flags them 'germline'. RNA and DNA tumours alike.
     *   --panel-of-normals   sites recurrent in normals (1000G PoN) -> flagged 'panel_of_normals'
     *   -L targets.bed       capture targets, already padded by prepare_target_bed
     * The files are staged under their own names, so the argument is the file name.
     */
    def germline_arg    = params.germline_resource ? "--germline-resource ${file(params.germline_resource.toString()).name}" : ''
    def pon_arg         = params.panel_of_normals  ? "--panel-of-normals ${file(params.panel_of_normals.toString()).name}" : ''
    def target_arg      = params.target_bed        ? '-L targets.bed' : ''
    """
    gatk --java-options "-Xmx${heap_gb}g" Mutect2 \
        -R ${reference} \
        -I ${tumor_bam} \
        ${normal_inputs} \
        ${normal_names} \
        ${germline_arg} \
        ${pon_arg} \
        ${target_arg} \
        ${f1r2_out} \
        --native-pair-hmm-threads ${task.cpus} \
        ${m2_extra} \
        -O ${tumor_id}_vs_normal_mutect2.vcf.gz

    ${learn_ob}

    gatk --java-options "-Xmx${heap_gb}g" FilterMutectCalls \
        -R ${reference} \
        -V ${tumor_id}_vs_normal_mutect2.vcf.gz \
        --stats ${tumor_id}_vs_normal_mutect2.vcf.gz.stats \
        ${ob_priors} \
        --filtering-stats ${tumor_id}_vs_normal_filtering_stats.tsv \
        ${filter_extra} \
        -O ${tumor_id}_vs_normal_mutect2_filter.vcf.gz

    gatk --java-options "-Xmx${heap_gb}g" SelectVariants \
        -R ${reference} \
        -V ${tumor_id}_vs_normal_mutect2_filter.vcf.gz \
        ${params.gatk} \
        -O ${tumor_id}_vs_normal_mutect2_snp.vcf

    bgzip ${tumor_id}_vs_normal_mutect2_snp.vcf

    bcftools index ${tumor_id}_vs_normal_mutect2_snp.vcf.gz
    """

    stub:
    """
    touch ${tumor_id}_vs_normal_mutect2_snp.vcf.gz
    touch ${tumor_id}_vs_normal_mutect2_snp.vcf.gz.csi
    touch ${tumor_id}_vs_normal_filtering_stats.tsv
    """
}
