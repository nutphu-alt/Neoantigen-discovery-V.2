/*
 * Caller consensus for ONE branch.
 *
 * A branch is Mutect2 + Strelka2 + one third caller, on one
 * sample set. Runs once per branch (6 tasks). The three per-caller VCFs arrive in
 * a FIXED order (gatk, strelka, third caller), set in main.nf.
 *
 * Three outputs:
 *
 *   tumor_specific_all_callers.vcf.gz
 *       variants found by ALL callers (`isec -n=N -c none -w1`). The record written is
 *       always the Mutect2 one.
 *
 *   tumor_specific_voted_callers.vcf.gz
 *       every site called by at least params.consensus_min_callers of the callers
 *       (default 2, so 2-of-3 and 3-of-3 sites). SITES ONLY (CHROM, POS,
 *       REF, ALT, INFO/NCALLERS, INFO/CALLERS): the callers' sample columns cannot
 *       be merged, and nothing downstream needs them -- VEP annotates the site and
 *       read_support counts alleles from the BAMs. This is the file VEP and
 *       read_support get.
 *
 *   <branch>_consensus_callers.tsv
 *       one row per site of the file above: n_callers, callers (';'-separated) and
 *       consensus ("3-of-3" / "2-of-3"). merge_annotation.R adds the last two to the
 *       final tables as the Consensus and Callers columns.
 *
 * Alleles are compared exactly (-c none), as everywhere else in the pipeline.
 */
process consensus_callers {

    tag "${branch}"
    label 'process_low'
    publishDir { "${params.outdir}/mode_${params.mode}/${branch}/consensus" }, mode: 'copy'

    conda "${moduleDir}/bcftools_env.yaml"

    input:
    tuple val(branch), val(callers), path(vcfs), path(idx)
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(branch), path("tumor_specific_all_callers.vcf.gz"), path("tumor_specific_all_callers.vcf.gz.csi"),     emit: unanimous
    tuple val(branch), path("tumor_specific_voted_callers.vcf.gz"), path("tumor_specific_voted_callers.vcf.gz.csi"), emit: voted
    tuple val(branch), path("${branch}_consensus_callers.tsv"),                                                      emit: table

    script:
    /*
     * -n=N is derived from the number of callers.
     *
     * `bcftools isec` WITHOUT -p / -w writes a plain site list to stdout:
     *     CHROM  POS  REF  ALT  <one 0/1 per input file, in command-line order>
     * e.g. "110" = called by the 1st and 2nd file only. That string is turned into
     * the caller names below.
     *
     * The upstream indices are staged via path(idx) but never named on the
     * command line -- bcftools finds them beside each VCF.
     */
    def vcf_list    = vcfs    instanceof List ? vcfs    : [vcfs]
    def caller_list = callers instanceof List ? callers : [callers]
    def n_callers   = vcf_list.size()
    if (caller_list.size() != n_callers) {
        error "consensus_callers ${branch}: ${caller_list.size()} caller names for ${n_callers} VCFs"
    }
    def min_votes = params.consensus_min_callers.toString().toInteger()
    if (min_votes < 1 || min_votes > n_callers) {
        error "params.consensus_min_callers must be between 1 and ${n_callers}, got ${min_votes}"
    }
    """
    # 1. unanimous consensus
    bcftools isec -n=${n_callers} -c none -w1 -Oz \\
        -o tumor_specific_all_callers.vcf.gz \\
        ${vcf_list.join(' ')}

    bcftools index tumor_specific_all_callers.vcf.gz

    # 2. sites called by at least ${min_votes} of the ${n_callers} callers, with who called them
    bcftools isec -n+${min_votes} -c none ${vcf_list.join(' ')} > sites_raw.tsv

    awk -F'\\t' -v OFS='\\t' -v names="${caller_list.join(',')}" -v n=${n_callers} '
        BEGIN { split(names, nm, ","); print "CHROM", "POS", "REF", "ALT", "n_callers", "callers", "consensus" }
        {
            k = 0; who = ""
            for (i = 1; i <= n; i++) if (substr(\$5, i, 1) == "1") { k++; who = who (who == "" ? "" : ";") nm[i] }
            print \$1, \$2, \$3, \$4, k, who, k "-of-" n
        }' sites_raw.tsv > ${branch}_consensus_callers.tsv

    # 3. the same sites as a sites-only VCF for VEP and read_support
    {
        printf '##fileformat=VCFv4.2\\n'
        printf '##FILTER=<ID=PASS,Description="All filters passed">\\n'
        printf '##INFO=<ID=NCALLERS,Number=1,Type=Integer,Description="Number of somatic callers with this PASS SNV in every tumour sample of the set">\\n'
        printf '##INFO=<ID=CALLERS,Number=.,Type=String,Description="Those callers">\\n'
        awk '{ printf "##contig=<ID=%s,length=%s>\\n", \$1, \$2 }' ${reference_fai}
        printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'
        awk -F'\\t' -v OFS='\\t' 'NR > 1 { who = \$6; gsub(";", ",", who); print \$1, \$2, ".", \$3, \$4, ".", "PASS", "NCALLERS=" \$5 ";CALLERS=" who }' ${branch}_consensus_callers.tsv
    } > sites.vcf

    bcftools sort -Oz -o tumor_specific_voted_callers.vcf.gz sites.vcf

    bcftools index tumor_specific_voted_callers.vcf.gz

    echo "consensus_callers ${branch}: \$(bcftools index -n tumor_specific_all_callers.vcf.gz) unanimous site(s), \$(bcftools index -n tumor_specific_voted_callers.vcf.gz) with >= ${min_votes} caller(s)"
    """

    stub:
    """
    touch tumor_specific_all_callers.vcf.gz tumor_specific_all_callers.vcf.gz.csi
    touch tumor_specific_voted_callers.vcf.gz tumor_specific_voted_callers.vcf.gz.csi
    touch ${branch}_consensus_callers.tsv
    """
}
