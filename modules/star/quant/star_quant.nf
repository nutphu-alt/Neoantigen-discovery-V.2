/*
 * STAR, SECOND run per tumour RNA sample -- transcriptome alignments for Salmon
 * (as nf-core/rnaseq "star_salmon").
 *
 * Why a second run: star_align_reads keeps --outSAMmultNmax 1 for variant calling. STAR applies
 * that limit to the transcriptome BAM too (STAR >= 2.5.2b), so a read mapping to several loci
 * would reach Salmon at one locus only. This run has no such limit and uses nf-core/rnaseq
 * 3.28.0's Salmon option set (params.star_quant). star_align_reads, and everything the
 * variant callers see, is unchanged -- so a -resume keeps all of it cached.
 *
 * Same cached STAR index (its GTF = params.gtf).
 * Like nf-core: --outSAMtype BAM Unsorted; this run's genome BAM is deleted at once (unused).
 *
 * Check: the transcriptome BAM's @SQ names must be exactly the transcripts of the Salmon
 * FASTA (salmon_reference) -- same GTF, so a mismatch means a stale cache (e.g. the GTF was
 * replaced without deleting <reference_cache>/star/<genome_version>). Fails here, before Salmon.
 */
process star_quant {

    tag "${sample_type}_${sample_id}"
    label 'process_high'
    publishDir "${params.outdir}/mode_${params.mode}/salmon/star_quant_logs", mode: 'copy', pattern: '*_Log.final.out'

    conda "${moduleDir}/star_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(reads)
    path(star_index_files)
    tuple path(transcripts), path(tx2gene)

    output:
    tuple val(sample_id), path("${sample_id}_Aligned.toTranscriptome.out.bam"), emit: bam
    path("${sample_id}_Log.final.out"),                                         emit: log

    script:
    def read_files_cmd = reads[0].name.endsWith('.gz') ? '--readFilesCommand zcat' : ''
    """
    STAR --runMode alignReads \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${star_index_files} \\
        --readFilesIn ${reads[0]} ${reads[1]} \\
        ${read_files_cmd} \\
        --outSAMtype BAM Unsorted \\
        --quantMode TranscriptomeSAM \\
        --outFileNamePrefix ${sample_id}_ \\
        ${params.star_quant}

    rm -f ${sample_id}_Aligned.out.bam

    samtools view -H ${sample_id}_Aligned.toTranscriptome.out.bam \\
      | awk -F'\\t' '\$1 == "@SQ" { sub(/^SN:/, "", \$2); print \$2 }' | LC_ALL=C sort > bam_transcripts.txt
    grep '^>' ${transcripts} | sed 's/^>//; s/[[:space:]].*//' | LC_ALL=C sort > fasta_transcripts.txt
    if ! cmp -s bam_transcripts.txt fasta_transcripts.txt; then
        echo "ERROR: transcripts in the STAR transcriptome BAM (\$(wc -l < bam_transcripts.txt)) differ from ${transcripts} (\$(wc -l < fasta_transcripts.txt))." >&2
        echo "       The STAR index and the Salmon reference were built from different GTFs -- delete the stale cache folder." >&2
        echo "       only in BAM: \$(LC_ALL=C comm -23 bam_transcripts.txt fasta_transcripts.txt | head -3 | tr '\\n' ' ')" >&2
        echo "       only in FASTA: \$(LC_ALL=C comm -13 bam_transcripts.txt fasta_transcripts.txt | head -3 | tr '\\n' ' ')" >&2
        exit 1
    fi
    echo "star_quant: \$(wc -l < bam_transcripts.txt) transcripts, same set as the Salmon FASTA"
    rm -f bam_transcripts.txt fasta_transcripts.txt
    """

    stub:
    """
    touch ${sample_id}_Aligned.toTranscriptome.out.bam ${sample_id}_Log.final.out
    """
}
