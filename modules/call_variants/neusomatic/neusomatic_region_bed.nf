/*
 * NeuSomatic region BED -- the WHOLE GENOME, one line per contig of the reference.
 *
 * NeuSomatic only scans the regions in --region_bed. Without capture
 * targets it scans the whole genome, matching Mutect2 and Strelka2, which run with
 * no -L / interval list. Built from the reference .fai, so it always has exactly
 * the reference's contig names and lengths -- it cannot drift from the FASTA.
 *
 * Runs ONCE. Deliberately NOT cached with storeDir: it takes a second, and a cached
 * copy would go stale silently if the reference were replaced in place (the trap
 * documented for the STAR index in nextflow.config).
 *
 * BED is 0-based, half-open: chr<TAB>0<TAB>length covers the whole contig.
 */
process neusomatic_region_bed {

    tag "whole_genome"
    label 'process_low'

    conda "${moduleDir}/bcftools_env.yaml"      // only awk is needed; reuses an existing env

    input:
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    path("neusomatic_region.bed")

    script:
    """
    awk -v OFS='\\t' '\$2 > 0 { print \$1, 0, \$2 }' ${reference_fai} > neusomatic_region.bed

    # Fail here rather than letting NeuSomatic scan nothing and report no calls
    if [ ! -s neusomatic_region.bed ]; then
        echo "ERROR: ${reference_fai} produced an empty region BED" >&2
        exit 1
    fi
    echo "neusomatic_region_bed: \$(wc -l < neusomatic_region.bed) contig(s), \$(awk '{ s += \$3 } END { print s }' neusomatic_region.bed) bp"
    """

    stub:
    """
    touch neusomatic_region.bed
    """
}
