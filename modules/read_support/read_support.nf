/*
 * Allele counts at the consensus sites in EVERY sample, straight from the
 * recalibrated BAMs -- one counting rule for all samples and all callers.
 * Feeds DNA_ALT_reads, RNA_ALT_reads, DNA_VAF_mean, RNA_VAF_mean and Clonal
 * in neoantigen_candidates_by_variant.csv.
 *
 * Why not the callers' own counts: the consensus VCF keeps only ONE tumour
 * sample's record (bcftools isec -w1), and the three callers count reads
 * differently (Mutect2 after local reassembly, DeepSomatic after downsampling,
 * Strelka2 as per-base tiers), so their numbers are not comparable.
 *
 * Runs once per branch (P1-P6), on that branch's voted consensus.
 * Reuses the intersect stage's bcftools env -- no new environment.
 */
process read_support {

    tag "${branch}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/${branch}/read_support" }, mode: 'copy'

    conda "${moduleDir}/../intersect_vcf/bcftools_env.yaml"

    input:
    tuple val(branch), path(vcf), path(vcf_idx)                         // this branch's voted consensus (sites-only VCF)
    tuple val(sample_types), val(sample_ids), path(bams), path(bais)    // all recalibrated BAMs
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(branch), path("consensus_allele_depths.tsv"), path("sample_types.tsv")

    script:
    def bam_list   = bams instanceof List ? bams : [bams]
    def id_list    = sample_ids   instanceof List ? sample_ids   : [sample_ids]
    def type_list  = sample_types instanceof List ? sample_types : [sample_types]
    // sample id -> sample type (tumor_rna / tumor_dna / normal_dna), taken from the
    // input folder as everywhere else in the pipeline, never from the file name
    def sample_map = [id_list, type_list].transpose().collect { pair -> "${pair[0]}\t${pair[1]}" }.join('\n')
    /*
     * -d 100000   bcftools' default caps each sample at 250 reads, which would
     *             truncate deep RNA sites
     * -q 20 -Q 20 minimum mapping / base quality (duplicates were removed upstream;
     *             mpileup also skips unmapped, secondary, QC-fail and duplicate reads)
     * AD per sample = REF, then every ALT mpileup saw at the site. The R step takes
     * the consensus ALT only, so a stray third allele is not counted as ALT -- but
     * it does count towards depth.
     * Sites with no reads in any sample are absent from the output (-> NA VAF).
     */
    """
    printf '%s\\n' "${sample_map}" > sample_types.tsv

    # An empty consensus is a legitimate result, but mpileup -R with no sites
    # writes nothing -- not even a header -- and bcftools query then fails.
    if [ "\$(bcftools index -n ${vcf})" -eq 0 ]; then
        printf '#[1]CHROM\\t[2]POS\\t[3]REF\\t[4]ALT\\n' > consensus_allele_depths.tsv
        exit 0
    fi

    bcftools mpileup \\
        -f ${reference} \\
        -R ${vcf} \\
        -a FORMAT/AD \\
        -d 100000 -q 20 -Q 20 \\
        -Ou \\
        ${bam_list.join(' ')} \\
      | bcftools query -H -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' \\
      > consensus_allele_depths.tsv
    """

    stub:
    """
    touch consensus_allele_depths.tsv sample_types.tsv
    """
}
