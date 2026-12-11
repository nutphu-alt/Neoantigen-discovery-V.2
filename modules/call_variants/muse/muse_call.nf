// Module to Call Somatic SNVs Using MuSE 2.1.2 -- tumour (RNA or DNA) vs pooled matched normal
process muse_call {

    tag "${sample_type}_${tumor_id}_vs_normal"
    label 'process_medium'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/muse/${sample_type}" }, mode: 'copy'

    conda "${moduleDir}/muse_env.yaml"

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    tuple path(known_snps), path(known_snps_idx)            // sump -D: the BQSR known SNPs + their .tbi

    /*
     * Raw sump VCF (every tier) plus call's candidate table, both published for audit.
     * PASS/SNP filtering, sample renaming and indexing happen in filter_muse_vcf.
     */
    output:
    tuple val(sample_type), val(tumor_id), val(normal_id), path("${tumor_id}_vs_normal_muse.vcf"), emit: vcf
    path("${tumor_id}_vs_normal.MuSE.txt"),                                                      emit: raw

    script:
    /*
     * Paired mode. MuSE takes ONE normal BAM, so it uses
     * the pooled normal from merge_normal_bams, like Strelka2.
     *   DNA tumours: recalibrated BAM, as for the other callers
     *   RNA tumours: UNSPLIT recalibrated BAM from apply_bqsr_rna (see that module)
     * NOTE: RNA is off-label -- MuSE is a DNA caller.
     *
     * -E / -G: sump's error model, per tumour type (params.muse_sump_dna / muse_sump_rna).
     * -n is passed to BOTH steps: in 2.1.2 sump's default is 0, which it rejects.
     * -D = params.known_snps:
     * 2.1.2's sump SEGFAULTS when -D is omitted (it opens the dbSNP file unconditionally),
     * so -D is effectively mandatory. Effect: at a position present in known_snps the PASS /
     * tier thresholds are doubled (~1% -> ~2% allele fraction) and the rsID goes into ID;
     * alleles are not compared. sump needs <file>.tbi (prepare_reference builds it) and STOPS
     * if that .tbi is older than the VCF -- i.e. known_snps was replaced in place (trap 3 in
     * nextflow.config): delete <reference_cache>/genome/<genome_version> and rerun.
     * Do not upgrade past 2.1.2 without changes: GitHub master (2025) requires call -n >= 10.
     */
    def is_rna   = sample_type == 'tumor_rna'
    def seq_type = (is_rna ? params.muse_sump_rna : params.muse_sump_dna).toString().trim()
    if (!(seq_type in ['-E', '-G'])) {
        error "params.muse_sump_${is_rna ? 'rna' : 'dna'} must be -E or -G, got '${seq_type}'"
    }
    """
    MuSE call \\
        -f ${reference} \\
        -O ${tumor_id}_vs_normal \\
        -n ${task.cpus} \\
        ${tumor_bam} \\
        ${normal_bam}

    # sump EXITS WITH AN ERROR when call found no candidates. Zero candidates is a legitimate
    # result (e.g. small test data), so write a header-only VCF instead.
    if awk '!/^#/ && NF { found = 1; exit } END { exit !found }' ${tumor_id}_vs_normal.MuSE.txt; then
        MuSE sump \\
            -I ${tumor_id}_vs_normal.MuSE.txt \\
            -O ${tumor_id}_vs_normal_muse.vcf \\
            ${seq_type} \\
            -n ${task.cpus} \\
            -D ${known_snps}
    else
        echo "WARNING: MuSE call found no candidate sites for ${tumor_id}; writing an empty VCF" >&2
        {
            printf '##fileformat=VCFv4.1\\n'
            printf '##FILTER=<ID=PASS,Description="Accept as a confident somatic mutation">\\n'
            awk '{ printf "##contig=<ID=%s,length=%s>\\n", \$1, \$2 }' ${reference_fai}
            printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tTUMOR\\tNORMAL\\n'
        } > ${tumor_id}_vs_normal_muse.vcf
    fi
    """

    stub:
    """
    touch ${tumor_id}_vs_normal_muse.vcf
    touch ${tumor_id}_vs_normal.MuSE.txt
    """
}
