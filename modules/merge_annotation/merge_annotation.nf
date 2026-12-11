process merge_annotation {

    tag "${branch}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/${branch}/neoantigen_candidates" }, mode: 'copy'

    conda "${moduleDir}/r_env_merge.yml"

    input:
    /*
     * One consensus VEP table and one cohort-wide expressed-genes table
     * (salmon_tpm's `expressed` output), so both are plain single paths.
     */
    // one task per branch (P1-P6); the branch's VEP table, read support and
    // caller-vote table arrive joined on the branch name
    tuple val(branch), path(vep_file), path(allele_depths), path(sample_types), path(consensus_table)
    path(expression_file)

    /*
     * Sequenza (human only): one confints + one segments file per tumour
     * DNA replicate, or an explicit EMPTY value for mouse -> "none" -> Clonal keeps
     * the diploid tumor_purity test.
     */
    tuple path(seqz_confints), path(seqz_segments)

    /*
     * candidates  one row per variant per transcript (full record; input for a
     *             future pMHC prediction step)
     * by_variant  one row per variant per gene, representative transcript from
     *             VEP's PICK flag, other isoforms' protein changes listed
     */
    output:
    tuple val(branch), path("neoantigen_candidates.csv"),             emit: candidates
    tuple val(branch), path("neoantigen_candidates_by_variant.csv"),  emit: by_variant

    script:
    def seqz_cp_list  = seqz_confints instanceof List ? seqz_confints : [seqz_confints]
    def seqz_seg_list = seqz_segments instanceof List ? seqz_segments : [seqz_segments]
    def seqz_cp_arg   = seqz_cp_list  ? seqz_cp_list.join(',')  : 'none'
    def seqz_seg_arg  = seqz_seg_list ? seqz_seg_list.join(',') : 'none'
    // bin/merge_annotation.R also strips the '##' metadata block from the VEP
    // --tab file before reading it; read.delim was taking the first '##' line
    // as the header, so every column name was wrong.
    //
    // The last arguments include the caller-vote table (-> Consensus and Callers
    // columns) and keep_unmatched. With tpm_threshold <= 0 there is no expression filter,
    // so variants whose gene symbol has no expression row are KEPT (TPM = NA) instead of
    // being dropped by the join; with a threshold > 0 the join drops them.
    def keep_unmatched = (params.tpm_threshold.toString().toDouble() <= 0) ? 'true' : 'false'
    """
    merge_annotation.R \\
        ${vep_file} ${expression_file} \\
        neoantigen_candidates.csv neoantigen_candidates_by_variant.csv \\
        ${allele_depths} ${sample_types} \\
        ${params.tumor_purity} ${params.clonal_pvalue} ${params.clonal_min_depth} \\
        ${consensus_table} ${keep_unmatched} \\
        ${seqz_cp_arg} ${seqz_seg_arg}
    """

    stub:
    """
    touch neoantigen_candidates.csv
    touch neoantigen_candidates_by_variant.csv
    """
}
