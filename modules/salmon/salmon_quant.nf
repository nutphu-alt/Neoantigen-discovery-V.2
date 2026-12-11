/*
 * Salmon, alignment-based mode, one task per tumour RNA sample.
 * Salmon 2.12.0 (salmon_env.yaml). As nf-core/rnaseq 3.28.0 star_salmon: salmon quant -t <transcripts.fa> -a <STAR
 * transcriptome BAM> --libType=<explicit>. Not passed: --geneMap (nf-core's gene table is by
 * gene_id; this pipeline sums by gene_name in salmon_tpm instead).
 *
 * --libType from params.salmon_libtype: ISF = paired, read 1 on the transcript's strand;
 * ISR = reverse-stranded; IU = unstranded;
 * A = let Salmon detect it. lib_format_counts.json (published) reports how many fragments
 * agreed with it -- salmon_tpm prints that ratio and warns when it is low.
 * Extra arguments: params.salmon (default none, as nf-core).
 */
process salmon_quant {

    tag "${sample_id}"
    label 'process_medium'
    publishDir "${params.outdir}/mode_${params.mode}/salmon", mode: 'copy'

    conda "${moduleDir}/salmon_env.yaml"

    input:
    tuple val(sample_id), path(bam)
    tuple path(transcripts), path(tx2gene)

    output:
    tuple val(sample_id), path("${sample_id}"), emit: quant

    script:
    """
    salmon quant \\
        --threads ${task.cpus} \\
        -t ${transcripts} \\
        -a ${bam} \\
        --libType=${params.salmon_libtype} \\
        ${params.salmon} \\
        -o ${sample_id}

    test -s ${sample_id}/quant.sf || { echo "ERROR: Salmon wrote no ${sample_id}/quant.sf" >&2; exit 1; }
    """

    stub:
    """
    mkdir -p ${sample_id}
    touch ${sample_id}/quant.sf ${sample_id}/lib_format_counts.json
    """
}
