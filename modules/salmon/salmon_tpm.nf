/*
 * Gene-level TPM from Salmon. Cohort level: one task over all tumour RNA samples.
 *
 * bin/salmon_tpm.py: gene TPM = sum of its transcripts' TPM (what tximport's summarizeToGene
 * does for abundance), grouped by gene_name -- the VEP merge key.
 * Writes two files (gene_symbol, Length, TPM_<sample>..., mean_TPM): all genes and expressed
 * genes. Length = the TPM-weighted mean effective transcript length
 * (tximport's length), averaged over samples; merge_annotation drops it anyway.
 * Expressed = mean_TPM >= params.tpm_threshold (<= 0 keeps every gene).
 */
process salmon_tpm {

    tag "rna_cohort"
    label 'process_low'
    publishDir "${params.outdir}/mode_${params.mode}/tpm_calculation", mode: 'copy'

    conda "${moduleDir}/python_env.yaml"

    input:
    path(quant_dirs)                    // one folder per sample, named by sample id, sorted
    tuple path(transcripts), path(tx2gene)

    output:
    path("rna_cohort_tpm.csv"),             emit: all
    path("rna_cohort_expressed_genes.csv"), emit: expressed

    script:
    def dirs = quant_dirs instanceof List ? quant_dirs : [quant_dirs]
    """
    salmon_tpm.py \\
        ${tx2gene} \\
        ${params.tpm_threshold} \\
        rna_cohort_tpm.csv \\
        rna_cohort_expressed_genes.csv \\
        ${dirs.join(' ')}
    """

    stub:
    """
    touch rna_cohort_tpm.csv rna_cohort_expressed_genes.csv
    """
}
