/*
 * Sequenza input: tumour DNA vs the POOLED normal -> binned seqz file.
 * One task per tumour DNA replicate. HUMAN samples only (see main.nf).
 *
 * Autosomes only, FIXED here (not a parameter):
 * chromosomes named 1-22 or chr1-chr22 in the reference .fai. Sex chromosomes
 * need the sample's sex, which the pipeline does not have; chrM and unplaced /
 * alt / decoy contigs carry no useful copy-number signal. Variants outside these
 * get Clonal = no_cnv_data. This is the ONLY place the list is chosen: the seqz
 * file then holds just these chromosomes, and run_sequenza.R fits all of them.
 * A reference with other names (e.g. RefSeq NC_000001.11) matches nothing and
 * the task stops with an error -- edit AUTOSOMES below for such a reference.
 *
 * The pooled normal is the one DeepSomatic / Strelka2 already use (both normal
 * replicates merged): Sequenza, like them, takes a single normal BAM.
 */
process sequenza_seqz {

    tag "${tumor_id}_vs_normal"
    label 'process_medium'

    conda "${moduleDir}/sequenza_utils_env.yaml"

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    path(gc_wiggle)

    output:
    tuple val(tumor_id), path("${tumor_id}.small.seqz.gz")

    script:
    """
    # autosomes of this reference: 1-22 or chr1-chr22
    AUTOSOMES='^(chr)?([1-9]|1[0-9]|2[0-2])\$'
    CHROMS=\$(cut -f1 ${reference_fai} | grep -E "\$AUTOSOMES" | tr '\\n' ' ')
    if [ -z "\$CHROMS" ]; then
        echo "ERROR: no chromosome named 1-22 or chr1-chr22 in ${reference_fai}" >&2
        exit 1
    fi

    # Disk space: bam2seqz streams into seqz_binning ("-" = stdout / stdin in sequenza-utils'
    # xopen), so the very large full-resolution seqz.gz is never written.
    set -o pipefail
    sequenza-utils bam2seqz \\
        -n ${normal_bam} -t ${tumor_bam} \\
        --fasta ${reference} -gc ${gc_wiggle} \\
        -C \$CHROMS \\
        -o - \\
    | sequenza-utils seqz_binning --seqz - -w 50 -o ${tumor_id}.small.seqz.gz
    """

    stub:
    """
    touch ${tumor_id}.small.seqz.gz
    """
}
