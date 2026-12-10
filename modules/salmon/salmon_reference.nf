/*
 * Salmon reference: transcript FASTA + transcript -> gene table, built
 * ONCE from the reference FASTA and params.gtf and cached with storeDir under
 * <reference_cache>/salmon/<genome_version>/ (like the STAR / BWA indices).
 *
 *   <gtf base>.transcripts.fa   rsem-prepare-reference --gtf (nf-core/rnaseq's default way to
 *                               make the transcript FASTA for star_salmon; RSEM 1.3.3)
 *   <gtf base>.tx2gene.tsv      transcript_id, gene_id, gene_name -- one line per GTF
 *                               'transcript' record; gene_name is the key the TPM table and the
 *                               VEP merge use
 *
 * The output names contain the GTF's base name, so a GTF with a NEW name gets a new cache entry.
 * A GTF replaced IN PLACE is not detected (storeDir keys on names) -- delete the cache folder,
 * as for the STAR index (trap 1 in nextflow.config). star_quant's header check catches it.
 * Checks: every transcript has a transcript_id and gene_id; FASTA and table list the same number.
 */
process salmon_reference {

    tag "${params.genome_version}"
    label 'process_medium'

    // per-tool switch -- cache bypassed for this run when force_rebuild_salmon is true
    storeDir { params.force_rebuild_salmon.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/salmon/${params.genome_version}" }

    conda "${moduleDir}/rsem_env.yaml"

    input:
    path(reference)
    path(gtf)

    output:
    tuple path("${gtf.baseName}.transcripts.fa"), path("${gtf.baseName}.tx2gene.tsv")

    script:
    """
    mkdir -p rsem
    rsem-prepare-reference --gtf ${gtf} --num-threads ${task.cpus} ${reference} rsem/genome
    mv rsem/genome.transcripts.fa ${gtf.baseName}.transcripts.fa
    rm -rf rsem

    awk -F'\\t' -v OFS='\\t' '
        \$3 == "transcript" {
            t = g = n = ""
            if (match(\$9, /transcript_id "[^"]+"/)) t = substr(\$9, RSTART + 15, RLENGTH - 16)
            if (match(\$9, /gene_id "[^"]+"/))       g = substr(\$9, RSTART + 9,  RLENGTH - 10)
            if (match(\$9, /gene_name "[^"]+"/))     n = substr(\$9, RSTART + 11, RLENGTH - 12)
            if (t == "" || g == "") { bad++; next }
            print t, g, n
        }
        END { if (bad) { printf "ERROR: %d transcript record(s) without transcript_id or gene_id\\n", bad > "/dev/stderr"; exit 1 } }
    ' ${gtf} > ${gtf.baseName}.tx2gene.tsv

    n_fa=\$(grep -c '^>' ${gtf.baseName}.transcripts.fa)
    n_tx=\$(cut -f1 ${gtf.baseName}.tx2gene.tsv | sort -u | wc -l)
    n_rows=\$(wc -l < ${gtf.baseName}.tx2gene.tsv)
    if [ "\$n_fa" -ne "\$n_tx" ] || [ "\$n_tx" -ne "\$n_rows" ]; then
        echo "ERROR: transcript FASTA has \$n_fa records, tx2gene \$n_rows rows / \$n_tx unique transcripts" >&2
        exit 1
    fi
    echo "salmon_reference: \$n_fa transcripts, \$(cut -f3 ${gtf.baseName}.tx2gene.tsv | sort -u | wc -l) gene names"
    """

    stub:
    """
    touch ${gtf.baseName}.transcripts.fa ${gtf.baseName}.tx2gene.tsv
    """
}
