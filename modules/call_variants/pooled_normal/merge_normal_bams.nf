/*
 * Pool the matched-normal replicates into ONE BAM for the four single-normal callers
 * (Strelka2, DeepSomatic, NeuSomatic and MuSE).
 *
 * Each of them takes a single normal BAM (unlike Mutect2, which accepts several
 * -I/-normal pairs), so "every tumour vs both normals" needs the normals merged
 * first. Runs ONCE.
 *
 * MuSE note: MuSE rejects a site when the normal has >= 2 ALT reads (or >= 3% VAF),
 * a COUNT threshold, so the pooled normal's doubled depth makes it slightly stricter
 * than a single replicate would be.
 *
 * Reads are copied unchanged (sequence, recalibrated qualities, MAPQ, RG ID).
 * Per-site depth becomes the SUM of the replicates and the normal VAF becomes
 * their depth-weighted average. Read-group IDs stay distinct; every @RG SM is
 * rewritten to one name so the pooled file is unambiguously a single sample.
 *
 * Do NOT run duplicate marking on this file: BQSR sets the same RGLB
 * (UNKNOWN_LIBRARY) on every sample, so MarkDuplicates would treat the two
 * replicates as one library and remove legitimate cross-library reads.
 * Duplicates were already removed per sample upstream.
 */
process merge_normal_bams {

    tag "normal_pooled"
    label 'process_medium'

    conda "${moduleDir}/../gatk/gatk_env.yaml"    // already has samtools 1.24 -- no new env

    input:
    tuple path(normal_bams), path(normal_bais)

    output:
    tuple val('normal_pooled'), path("normal_pooled.bam"), path("normal_pooled.bam.bai")

    script:
    def bam_list = normal_bams instanceof List ? normal_bams : [normal_bams]
    """
    samtools merge -@ ${task.cpus} merged_tmp.bam ${bam_list.join(' ')}

    samtools view -H merged_tmp.bam \
        | sed -E '/^@RG/ s/\\tSM:[^\\t]+/\\tSM:normal_pooled/' \
        > header.sam

    samtools reheader header.sam merged_tmp.bam > normal_pooled.bam
    samtools index -@ ${task.cpus} normal_pooled.bam

    # merged_tmp.bam is a full second copy of the pooled normal and not an output
    rm -f merged_tmp.bam
    """

    stub:
    """
    touch normal_pooled.bam normal_pooled.bam.bai
    """
}
