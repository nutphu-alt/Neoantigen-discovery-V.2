/*
 * Build every reference sidecar file ONCE, EVER.
 *
 * storeDir makes this a permanent cache: Nextflow checks whether the declared
 * outputs already exist there and, if they do, skips the task entirely and
 * reuses them. This survives a wiped work directory, a different launch
 * directory and runs without -resume, so the .fai and .dict are built on the
 * first run and never again.
 *
 * The genome version is part of the cache path so that switching genome builds
 * cannot silently reuse the wrong index. storeDir keys on output FILENAMES
 * only, not on input content, so without that the cache would be unsafe.
 *
 * Set --force_rebuild_reference true to bypass the cache for one run.
 *
 * Only the GENERATED files are emitted. The reference FASTA and the known-site
 * VCFs are not re-emitted as outputs, which keeps multi-gigabyte inputs from
 * being copied into the cache; main.nf pairs them back up.
 */
process prepare_reference {

    tag "prepare_reference"
    label 'process_low'
    // per-tool switch -- cache bypassed for this run when force_rebuild_reference is true
    storeDir { params.force_rebuild_reference.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/genome/${params.genome_version}" }

    conda "${moduleDir}/gatk_env.yaml"

    input:
    path(reference)
    path(known_snps)
    path(known_indels)

    output:
    tuple path("${reference}.fai"), path("${reference.baseName}.dict"), emit: ref_idx
    path("${known_snps}.tbi"),   emit: snps_idx
    path("${known_indels}.tbi"), emit: indels_idx

    script:
    // GATK resolves the dictionary by STRIPPING the extension, so it looks for
    // <basename>.dict. The previous `-O ${reference}.dict` wrote mm39.fa.dict,
    // which GATK would never find.
    // Java heap from task.memory (85 %), so concurrent JVMs cannot take 1/4 of the machine each
    def xmx = task.memory ? "-Xmx${Math.max(1024L, (task.memory.toMega() * 0.85) as long)}m" : ''
    """
    samtools faidx ${reference}

    gatk --java-options "${xmx}" CreateSequenceDictionary \
        -R ${reference} \
        -O ${reference.baseName}.dict

    gatk --java-options "${xmx}" IndexFeatureFile -I ${known_snps}
    gatk --java-options "${xmx}" IndexFeatureFile -I ${known_indels}
    """

    stub:
    """
    touch ${reference}.fai
    touch ${reference.baseName}.dict
    touch ${known_snps}.tbi
    touch ${known_indels}.tbi
    """
}
