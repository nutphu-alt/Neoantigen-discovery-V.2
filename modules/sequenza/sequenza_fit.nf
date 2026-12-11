/*
 * Sequenza fit: purity ("cellularity"), ploidy and allele-specific copy number
 * (CNt = total copies, A = major, B = minor) per segment. One task per tumour
 * DNA replicate. HUMAN samples only (see main.nf).
 *
 * Everything Sequenza writes is published, including <id>_alternative_solutions.txt:
 * ploidy is Sequenza's known weak point, and the alternatives show when the
 * chosen fit was a close call. The replicates come from one subject, so their
 * purity and ploidy should agree -- check that first when results look odd.
 */
process sequenza_fit {

    tag "${tumor_id}"
    label 'process_medium'
    publishDir { "${params.outdir}/mode_${params.mode}/copy_number/sequenza/${tumor_id}" }, mode: 'copy'

    conda "${moduleDir}/sequenza_r_env.yaml"

    input:
    tuple val(tumor_id), path(seqz)

    output:
    tuple val(tumor_id), path("${tumor_id}_confints_CP.txt"), path("${tumor_id}_segments.txt"), emit: cnv
    path("${tumor_id}_*"),                                                                     emit: all

    script:
    """
    run_sequenza.R ${seqz} ${tumor_id} ${task.cpus}
    """

    stub:
    """
    touch ${tumor_id}_confints_CP.txt ${tumor_id}_segments.txt
    """
}
