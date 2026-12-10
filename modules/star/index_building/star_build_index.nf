// Module to Build Reference Index for STAR Aligner
process star_index {

    tag "star_build_index"
    label 'process_high'

    /*
     * Permanent cache -- built once, skipped on every later run.
     * To use an index you built yourself, place it at
     *   ${params.reference_cache}/star/${params.genome_version}/star_index/
     * and this process will be skipped automatically; there is no flag to set.
     *
     * The STAR version is pinned in star_env.yaml because an index is NOT
     * portable between STAR releases.
     */
    // per-tool switch -- cache bypassed for this run when force_rebuild_star is true
    storeDir { params.force_rebuild_star.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/star/${params.genome_version}" }

    conda "${moduleDir}/star_env.yaml"

    input:
    path(reference)
    path(gtf)

    output:
    path("star_index")

    script:
    /*
     * STAR does NOT create --genomeDir; it aborts if the directory is absent,
     * so the declared output never existed.
     *
     * read_length is cast explicitly: a CLI override arrives as a String and
     * "150" - 1 is not valid arithmetic.
     */
    /*
     * --genomeSAindexNbases is scaled to the genome, as the STAR manual
     * requires: min(14, log2(GenomeLength)/2 - 1). The default of 14 is right
     * for a whole human or mouse genome but STAR itself warns it "may cause seg-fault at
     * the mapping step" on small references (e.g. a single-chromosome test run).
     */
    /*
     * --limitGenomeGenerateRAM = task.memory. STAR's default (31 GB) is
     * enough for mouse but a human GRCh38 index can need more, and STAR then stops with
     * "not enough memory for genome generation". Only a ceiling -- the index is unchanged.
     */
    def genome_ram = task.memory ? "--limitGenomeGenerateRAM ${task.memory.toBytes()}" : ''
    """
    mkdir -p star_index

    GENOME_LEN=\$(grep -v '^>' ${reference} | tr -d '\\n' | wc -c)
    SA_NBASES=\$(awk -v L="\$GENOME_LEN" 'BEGIN { n = int(log(L) / log(2) / 2 - 1); if (n > 14) n = 14; if (n < 4) n = 4; print n }')
    echo "genome length \$GENOME_LEN bp -> --genomeSAindexNbases \$SA_NBASES"

    STAR --runMode genomeGenerate \\
        --runThreadN ${task.cpus} \\
        --genomeDir star_index \\
        --genomeFastaFiles ${reference} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang ${(params.read_length as int) - 1} \\
        --genomeSAindexNbases \$SA_NBASES \\
        ${genome_ram}
    """

    stub:
    """
    mkdir -p star_index
    touch star_index/SA star_index/Genome star_index/genomeParameters.txt
    """
}
