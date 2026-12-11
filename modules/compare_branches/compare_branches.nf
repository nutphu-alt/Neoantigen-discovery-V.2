/*
 * Cross-branch comparison tables.
 *
 * Runs ONCE, after all six consensus branches. Reads
 *   - the six <branch>_consensus_callers.tsv tables (consensus_callers)
 *   - every caller's per-sample PASS-SNV VCF (5 callers x every tumour sample)
 * and writes five small tables to <outdir>/comparison/ (see bin/compare_branches.R):
 *
 *   caller_pass_counts.tsv          PASS SNVs per tumour sample per caller
 *   branch_summary.tsv              per branch: unanimous sites, extra majority-vote sites, total
 *   branch_site_matrix.tsv          every consensus site x the six branches
 *   branch_overlap_unanimous.tsv    branch x branch: shared unanimous sites
 *   branch_overlap_voted.tsv        the same for the voted sets (>= consensus_min_callers)
 *
 * Counts only -- nothing here is scored against a truth set. For a benchmark, score
 * the per-branch VCFs in <outdir>/<branch>/consensus/ and the per-caller VCFs in
 * <outdir>/variants/ with a dedicated tool.
 *
 * r_env_compare.yml has the same contents as the merge env (r-base only).
 */
process compare_branches {

    tag "all_branches"
    label 'process_low'
    publishDir "${params.outdir}/mode_${params.mode}/comparison", mode: 'copy'

    conda "${moduleDir}/r_env_compare.yml"

    input:
    path(consensus_tables)      // <branch>_consensus_callers.tsv, one per branch
    path(caller_vcfs)           // <sample>_vs_normal_<caller>_[pass_]snp.vcf.gz

    output:
    path("caller_pass_counts.tsv"),        emit: pass_counts
    path("branch_summary.tsv"),            emit: summary
    path("branch_site_matrix.tsv"),        emit: matrix
    path("branch_overlap_unanimous.tsv"),  emit: overlap_unanimous
    path("branch_overlap_voted.tsv"),      emit: overlap_voted

    script:
    // Logic lives in bin/compare_branches.R, which Nextflow puts on PATH. It reads the
    // staged files from the task directory by name pattern, so it takes no arguments.
    """
    compare_branches.R
    """

    stub:
    """
    touch caller_pass_counts.tsv branch_summary.tsv branch_site_matrix.tsv
    touch branch_overlap_unanimous.tsv branch_overlap_voted.tsv
    """
}
