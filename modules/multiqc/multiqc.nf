/*
 * MultiQC -- one QC report for the whole mode 3 run (runs once, at the end).
 *
 * Reads the logs and metrics that earlier steps already write; it changes no result:
 *   trim_reads        <id>_trimmomatic.log          reads kept after trimming
 *   star_quant        <id>_Log.final.out            RNA alignment rate
 *   remove_duplicate  <id>_dedup_metrics.txt       duplicate rate
 *   BQSR              <id>_BQSR.table               base-quality recalibration
 *   salmon_quant      <id>/                         RNA mapping rate, library type
 * Inputs are staged under qc/ so that MultiQC scans only them.
 */
process multiqc {

    publishDir "${params.outdir}/mode_${params.mode}/multiqc", mode: 'copy'

    conda "${moduleDir}/multiqc_env.yaml"

    input:
    path(qc_files, stageAs: 'qc/*')

    output:
    path("multiqc_report.html"), emit: report
    path("multiqc_report_data"), emit: data

    script:
    """
    multiqc --force \\
        --title "${params.multiqc_title}" \\
        --filename multiqc_report.html \\
        ${params.multiqc} \\
        qc/
    """

    stub:
    """
    touch multiqc_report.html
    mkdir -p multiqc_report_data
    """
}
