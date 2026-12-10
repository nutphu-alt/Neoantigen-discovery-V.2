/*
 * Capture-target regions for exome / panel data.
 *
 * Runs ONCE, and only when params.target_bed is set. Every somatic caller is then
 * restricted to these regions:
 *   Mutect2      -L targets.bed
 *   Strelka2     --callRegions targets.bed.gz        (bgzipped + tabix, as Strelka requires)
 *   DeepSomatic  --regions=targets.bed
 *   NeuSomatic   --region_bed targets.bed            (replaces the whole-genome BED)
 *   MuSE         MuSE call has no region option, so filter_muse_vcf keeps only calls
 *                inside the targets (bcftools view -T)
 * With params.target_bed = null nothing changes: every caller scans the whole genome.
 *
 * What is done to the BED (input may be plain or gzipped; only columns 1-3 are used):
 *   - intervals on contigs that are not in the reference .fai are DROPPED (e.g.
 *     *_alt contigs when the reference has none)
 *     -- their number is printed to the task log
 *   - each interval is padded by params.target_padding bp on both sides (default 100,
 *     the GATK exome convention), clipped to the contig ends
 *   - sorted in .fai order and overlapping / touching intervals merged
 * Deliberately NOT cached with storeDir: it takes seconds, and a cached copy would go
 * stale silently if the BED or the reference were replaced in place.
 */
process prepare_target_bed {

    tag "targets"
    label 'process_low'

    conda "${moduleDir}/bcftools_env.yaml"       // bgzip + tabix (htslib); the rest is awk / sort

    input:
    path(raw_bed, stageAs: 'input_targets/*')
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple path("targets.bed"), path("targets.bed.gz"), path("targets.bed.gz.tbi")

    script:
    def pad = params.target_padding.toString().toInteger()
    """
    case "${raw_bed}" in
        *.gz) zcat ${raw_bed} ;;
        *)    cat  ${raw_bed} ;;
    esac \\
      | awk -v OFS='\\t' 'NF >= 3 && \$1 !~ /^(#|track|browser)/ { print \$1, \$2, \$3 }' > raw.bed

    # keep the reference's contigs, pad, clip to the contig ends, sort in .fai order, merge
    awk -v OFS='\\t' -v pad=${pad} '
        NR == FNR { len[\$1] = \$2; ord[\$1] = FNR; next }
        (\$1 in len) {
            s = \$2 - pad; if (s < 0) s = 0
            e = \$3 + pad; if (e > len[\$1]) e = len[\$1]
            if (e > s) print ord[\$1], \$1, s, e
            next
        }
        { dropped++; seen[\$1] = 1 }
        END {
            if (dropped) {
                n = 0; for (c in seen) n++
                printf "prepare_target_bed: dropped %d interval(s) on %d contig(s) not in the reference\\n", dropped, n > "/dev/stderr"
            }
        }
    ' ${reference_fai} raw.bed \\
      | sort -k1,1n -k3,3n -k4,4n \\
      | awk -v OFS='\\t' '
            { if (c == \$2 && \$3 <= e) { if (\$4 > e) e = \$4; next }
              if (c != "") print c, s, e
              c = \$2; s = \$3; e = \$4 }
            END { if (c != "") print c, s, e }' > targets.bed

    # Fail here rather than letting the callers run on nothing
    if [ ! -s targets.bed ]; then
        echo "ERROR: no target interval is on a contig of the reference -- check params.target_bed and the contig names (chr1 vs 1)" >&2
        exit 1
    fi

    bgzip -c targets.bed > targets.bed.gz
    tabix -p bed targets.bed.gz

    echo "prepare_target_bed: \$(wc -l < targets.bed) interval(s), \$(awk '{ s += \$3 - \$2 } END { print s }' targets.bed) bp after padding (${pad} bp)"
    """

    stub:
    """
    touch targets.bed targets.bed.gz targets.bed.gz.tbi
    """
}
