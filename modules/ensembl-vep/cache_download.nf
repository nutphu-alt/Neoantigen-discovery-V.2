/*
 * Download the Ensembl VEP cache ONCE, EVER.
 *
 * Used only when params.vep_cache is NOT set. If you already have a cache
 * (e.g. a read-only site-wide copy on HPC), point params.vep_cache at it and
 * this process never runs.
 *
 * storeDir makes the download permanent: Nextflow checks whether the declared
 * output already exists there and skips the task if so, surviving a wiped work
 * directory and runs without -resume.
 *
 * Unlike the STAR index, this cache key is COMPLETE. A VEP cache is fully
 * determined by species, cache type, cache version and assembly -- all four
 * are in the storeDir path -- and it is downloaded rather than derived from
 * local files, so no input can change underneath it. There is no staleness
 * trap here (contrast the STAR/known-sites traps documented in
 * nextflow.config).
 *
 * Downloads over HTTPS with curl instead of VEP's INSTALL.pl, which cannot resume a broken
 * download (the human 116 cache is 27.6 GB):
 *   1. curl -C - (resume), retried until the size matches the server's Content-Length.
 *      The partial file lives in <reference_cache>/vep/_partial/, OUTSIDE the task's work
 *      directory, so a retried task, a failed run and -resume all continue it.
 *   2. Checked with `sum` against Ensembl's CHECKSUMS file (same format). A mismatch deletes the file and fails the attempt.
 *   3. Extracted into vep_cache/ (the same layout INSTALL.pl -a c made), then the tarball
 *      is deleted. storeDir then moves vep_cache/ into the cache.
 * The task is retried up to 3 times (errorStrategy below); each attempt resumes.
 * It runs on the host in a small conda env (curl), not in the VEP container.
 * It starts at launch (no upstream input), in parallel with trimming / alignment.
 */
process cache_download {

    tag "${vep_opts.cache_dir_name}"
    label 'process_low'

    // per-tool switch -- cache bypassed for this run when force_rebuild_vep is true
    storeDir { params.force_rebuild_vep.toString().toBoolean()
                 ? null
                 : "${params.reference_cache}/vep/${vep_opts.cache_dir_name}_${params.vep_cache_version}_${params.genome_version}" }

    conda "${moduleDir}/download_env.yaml"

    errorStrategy 'retry'
    maxRetries    3

    input:
    val(vep_opts)       // map built in main.nf: species, cache_dir_name, type_flag

    output:
    path("vep_cache")

    script:
    /*
     * File name = INSTALL.pl's: <cache_dir_name>_vep_<version>_<assembly>.tar.gz, e.g.
     * homo_sapiens_vep_116_GRCh38.tar.gz, homo_sapiens_merged_vep_116_GRCh38.tar.gz,
     * mus_musculus_vep_116_GRCm39.tar.gz. indexed_vep_cache = the tabix-indexed caches
     * that INSTALL.pl itself downloads.
     * The partial-download folder is made absolute here (reference_cache may be relative
     * to the launch folder).
     */
    def cache_sub   = "${vep_opts.cache_dir_name}/${params.vep_cache_version}_${params.genome_version}"
    def tarball     = "${vep_opts.cache_dir_name}_vep_${params.vep_cache_version}_${params.genome_version}.tar.gz"
    def base_url    = "https://ftp.ensembl.org/pub/release-${params.vep_cache_version}/variation/indexed_vep_cache"
    def partial_dir = file("${params.reference_cache}/vep/_partial").toString()
    """
    set -o pipefail
    URL="${base_url}/${tarball}"
    PART="${partial_dir}/${tarball}"
    mkdir -p "${partial_dir}"

    # 1. expected size from the server
    want=\$(curl -sSIL --max-time 120 "\$URL" | tr -d '\\r' | awk 'tolower(\$1) == "content-length:" { n = \$2 } END { print n + 0 }') || want=0
    if [ "\$want" -le 0 ]; then
        echo "ERROR: could not get the size of \$URL -- check the network and that release ${params.vep_cache_version} has this cache" >&2
        exit 1
    fi
    echo "cache_download: \$URL (\$want bytes) -> \$PART"

    # 2. download / resume until the size matches (curl aborts a stalled transfer after
    #    5 min below 10 kB/s; the loop then resumes it)
    for try in \$(seq 1 30); do
        have=\$(stat -c %s "\$PART" 2>/dev/null || echo 0)
        [ "\$have" -eq "\$want" ] && break
        if [ "\$have" -gt "\$want" ]; then
            echo "partial file is larger than the remote file -- starting again" >&2
            rm -f "\$PART"; have=0
        fi
        echo "cache_download: try \$try, \$have / \$want bytes so far (\$(date '+%F %T'))"
        curl -fSL -C - --retry 5 --retry-delay 30 --connect-timeout 60 \\
             --speed-limit 10240 --speed-time 300 -o "\$PART" "\$URL" || sleep 30
    done
    have=\$(stat -c %s "\$PART" 2>/dev/null || echo 0)
    if [ "\$have" -ne "\$want" ]; then
        echo "ERROR: download incomplete (\$have / \$want bytes); the partial file is kept and the next attempt resumes it" >&2
        exit 1
    fi

    # 3. checksum: Ensembl's CHECKSUMS = `sum` output (checksum, 1 kB blocks, name)
    expected=\$(curl -sSL --max-time 120 "${base_url}/CHECKSUMS" | awk -v f="${tarball}" '\$3 == f { print \$1, \$2 }') || expected=""
    if [ -z "\$expected" ]; then
        echo "ERROR: ${tarball} not listed in ${base_url}/CHECKSUMS" >&2
        exit 1
    fi
    got=\$(sum "\$PART" | awk '{ print \$1, \$2 }')
    if [ "\$got" != "\$expected" ]; then
        echo "ERROR: checksum mismatch for ${tarball} (got \$got, expected \$expected) -- deleted; the next attempt downloads it again" >&2
        rm -f "\$PART"
        exit 1
    fi
    echo "cache_download: checksum OK (\$got)"

    # 4. extract into the layout VEP's --dir_cache expects, then drop the tarball
    rm -rf vep_cache
    mkdir -p vep_cache
    tar -xzf "\$PART" -C vep_cache
    test -d "vep_cache/${cache_sub}" || {
        echo "ERROR: ${tarball} extracted but vep_cache/${cache_sub} was not created" >&2
        ls -R vep_cache | head -50 >&2
        exit 1
    }
    rm -f "\$PART"
    echo "cache_download: vep_cache/${cache_sub} ready (\$(du -sh vep_cache | cut -f1))"
    """

    stub:
    """
    mkdir -p vep_cache/${vep_opts.cache_dir_name}/${params.vep_cache_version}_${params.genome_version}
    touch    vep_cache/${vep_opts.cache_dir_name}/${params.vep_cache_version}_${params.genome_version}/info.txt
    """
}
