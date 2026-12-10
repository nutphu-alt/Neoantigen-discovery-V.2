/*
 * Restore NM / MD tags on the RNA tumour BAMs -- NeuSomatic branch only.
 *
 * NeuSomatic turns three alignment tags into per-read features: NM (edit
 * distance), AS (alignment score) and XS (suboptimal score). It was trained on
 * BWA-MEM alignments, which carry all three; a missing tag is read as the
 * "perfect" value. BWA DNA BAMs (tumour DNA and the pooled normal) keep their
 * tags through Picard and BQSR. STAR writes NH HI AS nM by default -- no NM -- so
 * without this step every RNA read looked mismatch-free to the model, and RNA
 * tumours were scored against a DNA normal that does carry NM.
 *
 * samtools calmd recomputes NM and MD from each record's CIGAR and the reference.
 * It runs AFTER SplitNCigarReads and BQSR, so the values describe each split
 * piece, not the original spliced read. AS and XS cannot be made BWA-like (STAR
 * scores the pair; it has no XS).
 *
 * Only NeuSomatic receives these BAMs; Mutect2, Strelka2 and read_support do not.
 * Not published -- an intermediate, as large as the input BAM.
 */
process calmd_rna {

    tag "${sample_type}_${sample_id}"
    label 'process_medium'

    conda "${moduleDir}/../gatk/gatk_env.yaml"     // samtools 1.24 -- no new env

    input:
    tuple val(sample_type), val(sample_id), path(bam), path(bai)
    tuple path(reference), path(reference_fai), path(reference_dict)

    output:
    tuple val(sample_type), val(sample_id), path("${sample_id}_calmd.bam"), path("${sample_id}_calmd.bam.bai")

    script:
    /*
     * -b: compressed BAM out. calmd keeps record order, so the output is still
     * coordinate-sorted and only needs re-indexing. Unmapped records kept by
     * STAR's --outSAMunmapped Within pass through unchanged; NeuSomatic drops
     * them anyway (MAPQ 0 < --min_mapq).
     */
    """
    samtools calmd -@ ${task.cpus} -b ${bam} ${reference} > ${sample_id}_calmd.bam
    samtools index -@ ${task.cpus} ${sample_id}_calmd.bam
    """

    stub:
    """
    touch ${sample_id}_calmd.bam
    touch ${sample_id}_calmd.bam.bai
    """
}
