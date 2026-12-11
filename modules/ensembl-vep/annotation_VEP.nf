// Annotate the consensus variants with Ensembl VEP, keep missense only
process annotation_VEP {

    tag "${branch}"
    label 'process_medium'
    publishDir { "${params.outdir}/mode_${params.mode}/${branch}/annotated" }, mode: 'copy'

    // container is set in nextflow.config, pinned to the cache version

    /*
     * ONE input VCF per branch (P1-P6) -- that branch's voted consensus
     * (consensus_callers: sites called by >= params.consensus_min_callers callers).
     * The branch name travels with the files and sets the output folder.
     */
    input:
    tuple val(branch), path(vcf), path(vcf_idx)
    path(vep_cache)
    val(vep_opts)       // map built in main.nf: species, cache_dir_name, type_flag

    output:
    tuple val(branch), path("consensus_missense.txt"),      emit: missense
    tuple val(branch), path("consensus_vep_summary.html"),  emit: summary

    script:
    /*
     * Fixed here:
     *  - the staged vep_cache input was never referenced; VEP would have looked
     *    in its default ~/.vep inside the container and found nothing.
     *    Now --dir_cache points at the staged directory.
     *  - --species / --assembly / --cache_version are passed explicitly, so VEP
     *    cannot silently pick a different cache that happens to be present.
     *  - --merged / --refseq is added when the cache type needs it; VEP cannot
     *    find a merged or RefSeq cache without the matching flag.
     *  - --fork uses task.cpus instead of a hard-coded 4.
     *  - --filter is NOT a vep option (it belongs to filter_vep), so vep would
     *    have aborted on an unknown argument. Filtering is now a separate
     *    filter_vep step.
     *
     * The filter uses `match`, not `is`. VEP writes compound consequences as
     * one comma-joined field, e.g. "missense_variant,splice_region_variant".
     * filter_vep's `is` is a whole-string `eq` and only splits multi-value
     * fields when a DIGIT precedes the comma, so `is missense_variant` silently
     * drops every missense variant carrying a second term. Verified by running
     * VEP's own release-112 FilterSet.pm; that code is unchanged in 116.3.
     * See params.vep_filter.
     */
    def cache_subdir = "${vep_opts.cache_dir_name}/${params.vep_cache_version}_${params.genome_version}"
    """
    # Fail fast with a readable message instead of VEP's own cache error
    test -d "${vep_cache}/${cache_subdir}" || {
        echo "ERROR: expected VEP cache at ${vep_cache}/${cache_subdir}" >&2
        echo "Found instead:" >&2
        ls "${vep_cache}" >&2
        exit 1
    }

    vep \\
        ${params.VEP} \\
        --dir_cache ${vep_cache} \\
        --species ${vep_opts.species} \\
        --assembly ${params.genome_version} \\
        --cache_version ${params.vep_cache_version} \\
        ${vep_opts.type_flag} \\
        --fork ${task.cpus} \\
        --stats_file consensus_vep_summary.html \\
        -i ${vcf} \\
        -o consensus_vep_all.txt

    # Guard: VEP exits 0 even when it skips every input
    # line, e.g. "Chromosome chr19 not found in annotation sources or synonyms"
    # with an empty or wrong cache. The run then "succeeded" with an empty
    # candidate table. A variant on a contig the cache knows always gets at
    # least one row (intergenic at worst), so variants in + no rows out is never
    # a real result -> fail. Some lines skipped -> warn only. Zero MISSENSE rows
    # (after filter_vep below) is a legitimate result and is NOT checked.
    n_in=\$(zcat ${vcf} | grep -vc '^#' || true)
    n_out=\$(grep -vc '^#' consensus_vep_all.txt || true)
    if [ "\$n_in" -gt 0 ] && [ "\$n_out" -eq 0 ]; then
        echo "ERROR: VEP annotated none of the \$n_in consensus variants -- check the VEP cache (species, version, assembly) and that the contig names match it" >&2
        cat consensus_vep_all.txt_warnings.txt >&2 2>/dev/null || true
        exit 1
    fi
    if [ -s consensus_vep_all.txt_warnings.txt ]; then
        echo "WARNING: VEP skipped some input lines (first 20 shown):" >&2
        head -20 consensus_vep_all.txt_warnings.txt >&2
    fi

    filter_vep \\
        --format tab \\
        --force_overwrite \\
        -i consensus_vep_all.txt \\
        -o consensus_missense.txt \\
        --filter "${params.vep_filter}"
    """

    stub:
    """
    touch consensus_missense.txt
    touch consensus_vep_summary.html
    """
}
