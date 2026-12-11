#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * Neoantigen discovery: one run, six consensus branches.
 *
 * Everything the branches share is run once; only the consensus, annotation and final
 * tables are done per branch.
 *
 *   run ONCE          trimming, STAR / BWA alignment, duplicate removal,
 *                     SplitNCigarReads, BQSR, pooled normal, Salmon TPM
 *   once per tumour   Mutect2, Strelka2, DeepSomatic, NeuSomatic, MuSE
 *   sample            (all five callers, on RNA and DNA tumours, each with its
 *                     own RNA handling)
 *   per sample set    intersect_variants: "PASS SNV in every tumour sample", for
 *                     rna_dna (all tumours) and dna_only (tumour DNA) -> 10 tasks
 *   per BRANCH        consensus_callers, annotation_VEP, read_support,
 *                     merge_annotation -> results under <outdir>/<branch>/
 *
 *   branch                     third caller   samples that must agree
 *   P1_deepsomatic_rna_dna     DeepSomatic    all tumours (RNA + DNA)
 *   P2_neusomatic_rna_dna      NeuSomatic     all tumours (RNA + DNA)
 *   P3_muse_rna_dna            MuSE           all tumours (RNA + DNA)
 *   P4_deepsomatic_dna_only    DeepSomatic    tumour DNA only
 *   P5_neusomatic_dna_only     NeuSomatic     tumour DNA only
 *   P6_muse_dna_only           MuSE           tumour DNA only
 *
 * Every branch also uses Mutect2 and Strelka2. The RNA + DNA and the DNA-only branches
 * reuse the same caller runs: the only thing that differs is WHICH samples go into the
 * intersect -- so that is the only thing done twice.
 *
 * Results:
 *   - expression filter mean_TPM >= 1 (params.tpm_threshold)
 *   - each branch keeps sites called by at least 2 of its 3 callers; the final tables
 *     carry Consensus ("3-of-3" / "2-of-3") and Callers columns. The unanimous VCF
 *     is written per branch as well.
 *   - comparison tables across branches (compare_branches) and trace/report
 *
 * All parameter defaults live in nextflow.config -- not re-declared here.
 */

// --- Import modules ---
include { fastqc_raw_reads }                        from './modules/fastqc/fastqc_raw_reads/fastqc_raw_reads.nf'
include { trim_reads }                              from './modules/trimmomatic/trim_reads.nf'
include { fastqc_trimmed_reads }                    from './modules/fastqc/fastqc_trimmed_reads/fastqc_trimmed_reads.nf'
include { star_index }                              from './modules/star/index_building/star_build_index.nf'
include { star_align_reads }                        from './modules/star/align/star_align_reads.nf'
include { bwa_index }                               from './modules/bwa/index_building/bwa_build_index.nf'
include { bwa_align_reads as bwa_tumor
        ; bwa_align_reads as bwa_normal }           from './modules/bwa/align/bwa_align_reads.nf'
include { remove_duplicate }                        from './modules/picard/remove_duplicate.nf'
include { prepare_reference }                       from './modules/prepare_reference/prepare_reference.nf'
include { split_n_cigar }                           from './modules/split_n_cigar/split_n_cigar.nf'
include { BQSR }                                    from './modules/base_score_recalibration/BQSR.nf'
include { merge_normal_bams }                       from './modules/call_variants/pooled_normal/merge_normal_bams.nf'
include { prepare_target_bed }                      from './modules/target_bed/prepare_target_bed.nf'
include { gatk_mutect2 }                            from './modules/call_variants/gatk/gatk_mutect2.nf'
include { strelka_somatic }                         from './modules/call_variants/strelka/strelka_somatic.nf'
include { filter_strelka_vcf }                      from './modules/call_variants/strelka/filter_strelka_vcf.nf'
include { deepsomatic_call }                        from './modules/call_variants/deepsomatic/deepsomatic.nf'
include { index_deepsomatic_vcf }                   from './modules/call_variants/deepsomatic/index_vcf.nf'
include { neusomatic_region_bed }                   from './modules/call_variants/neusomatic/neusomatic_region_bed.nf'
include { calmd_rna }                               from './modules/call_variants/neusomatic/calmd_rna.nf'
include { neusomatic_call }                         from './modules/call_variants/neusomatic/neusomatic_call.nf'
include { filter_neusomatic_vcf }                   from './modules/call_variants/neusomatic/filter_neusomatic_vcf.nf'
include { apply_bqsr_rna }                          from './modules/call_variants/muse/apply_bqsr_rna.nf'
include { muse_call }                               from './modules/call_variants/muse/muse_call.nf'
include { filter_muse_vcf }                         from './modules/call_variants/muse/filter_muse_vcf.nf'
include { intersect_variants }                      from './modules/intersect_vcf/intersect_variants.nf'
include { consensus_callers }                       from './modules/intersect_vcf/consensus_callers.nf'
include { cache_download }                          from './modules/ensembl-vep/cache_download.nf'
include { annotation_VEP }                          from './modules/ensembl-vep/annotation_VEP.nf'
include { star_quant }                              from './modules/star/quant/star_quant.nf'
include { salmon_reference }                        from './modules/salmon/salmon_reference.nf'
include { salmon_quant }                            from './modules/salmon/salmon_quant.nf'
include { salmon_tpm }                              from './modules/salmon/salmon_tpm.nf'
include { read_support }                            from './modules/read_support/read_support.nf'
include { sequenza_gc_wiggle }                      from './modules/sequenza/sequenza_gc_wiggle.nf'
include { sequenza_seqz }                           from './modules/sequenza/sequenza_seqz.nf'
include { sequenza_fit }                            from './modules/sequenza/sequenza_fit.nf'
include { merge_annotation }                        from './modules/merge_annotation/merge_annotation.nf'
include { compare_branches }                        from './modules/compare_branches/compare_branches.nf'
include { multiqc }                                 from './modules/multiqc/multiqc.nf'


/*
 * VEP naming for the configured species and cache type.
 *
 *   species        -> VEP's --species value: lowercase, never suffixed
 *   cache_dir_name -> the cache's folder name; INSTALL.pl takes it as
 *                     --SPECIES, and RefSeq / merged caches carry a suffix
 *   type_flag      -> VEP cannot find a merged or RefSeq cache without
 *                     --merged / --refseq, so the flag travels with the name
 */
def vep_options(species, cache_type) {
    def sp = species.toString().toLowerCase()
    if (cache_type == 'ensembl') return [species: sp, cache_dir_name: sp,              type_flag: '']
    if (cache_type == 'merged')  return [species: sp, cache_dir_name: "${sp}_merged", type_flag: '--merged']
    if (cache_type == 'refseq')  return [species: sp, cache_dir_name: "${sp}_refseq", type_flag: '--refseq']
    error "Unsupported vep_cache_type '${cache_type}' -- use ensembl, merged or refseq"
}


/*
 * One caller's tumour VCFs for one sample set, as ONE item:
 *     (mode, caller, [vcfs], [indices])
 *
 *   mode 'rna_dna'   every tumour sample (RNA and DNA)  -- branches P1-P3
 *   mode 'dna_only'  the tumour DNA samples only        -- branches P4-P6
 *
 * Sorted by sample id, so the intersect command line -- and -resume -- are the
 * same on every run. Fails loudly on a sample type that is not a tumour (a
 * wiring bug: every caller is paired and emits tumour VCFs only) and on an
 * empty set (e.g. no tumour DNA sample at all), which would otherwise show up
 * as a branch that silently never runs.
 */
def tumour_set(vcf_ch, caller, mode) {
    return vcf_ch
        .map { type, id, vcf, idx ->
            if (!(type in ['tumor_rna', 'tumor_dna'])) error "${caller} emitted a non-tumour VCF: ${type} ${id}"
            tuple(type, id, vcf, idx)
        }
        .filter { type, _id, _vcf, _idx -> mode == 'rna_dna' || type == 'tumor_dna' }
        .toSortedList { a, b -> a[1] <=> b[1] }
        .map { rows ->
            if (rows.size() == 0) error "No tumour VCF for caller '${caller}' in sample set '${mode}' -- check the input folders"
            tuple(mode, caller, rows.collect { r -> r[2] }, rows.collect { r -> r[3] })
        }
}


// --- Workflow definition ---
workflow {

    // Input channels
    tumor_rna_ch    = channel.fromFilePairs(params.tumor_rna_reads, checkIfExists: true)
                        .map { sample_id, reads -> tuple('tumor_rna', sample_id, reads) }
    tumor_dna_ch    = channel.fromFilePairs(params.tumor_dna_reads, checkIfExists: true)
                        .map { sample_id, reads -> tuple('tumor_dna', sample_id, reads) }
    normal_dna_ch   = channel.fromFilePairs(params.normal_dna_reads, checkIfExists: true)
                        .map { sample_id, reads -> tuple('normal_dna', sample_id, reads) }
    reads_ch        = tumor_rna_ch.concat(tumor_dna_ch, normal_dna_ch) // Combine all read channels

    /*
     * Sample ids must be unique across the three input folders.
     * The id is the FASTQ name minus _1/_2, and every output file is named by it, so the
     * same id in two folders (e.g. P01 in tumor_rna/ and tumor_dna/) would collide when
     * the files meet in intersect_variants, read_support and compare_branches, and give
     * two BAMs the same read-group sample name. 'normal_pooled' is the pooled normal's name.
     */
    reads_ch
        .map { _type, id, _reads -> id }
        .toList()
        .subscribe { ids ->
            def dup = ids.countBy { i -> i }.findAll { _id, n -> n > 1 }.keySet()
            if (dup) error "Sample ids must be unique across tumor_rna, tumor_dna and normal_dna -- found more than once: ${dup.join(', ')}"
            if ('normal_pooled' in ids) error "'normal_pooled' is reserved for the pooled normal -- rename that sample's FASTQ files"
        }

    /*
     * Reference files are opened inside each mode, so a mode only needs the files it uses:
     *   mode 1  reads only
     *   mode 2  reads + adapters
     *   mode 3  reads + adapters + reference, GTF, known SNPs / indels (+ the Mutect2 resources)
     * checkIfExists stops the run at launch if one of them is missing.
     */


    // Workflow steps

    def executionMode = params.mode.toString().toInteger()

    /*
     * STAR, BWA, Salmon, Sequenza, the reference sidecars and the VEP cache all use
     * storeDir, so they skip themselves when already present. The force_rebuild_* params
     * (nextflow.config) bypass one cache for a single run. Every boolean param must be
     * coerced with .toString().toBoolean(): under the v2 parser a CLI override such as
     * `--flag false` arrives as the STRING "false", which is truthy.
     */

    // Mode 1: FastQC on raw reads

    if(executionMode == 1){

        log.info "=========================================="
        log.info "=========================================="
        log.info "                  MODE 1                 "
        log.info "           FastQC on raw reads            "
        log.info "=========================================="
        log.info "=========================================="

        fastqc_raw_reads(reads_ch)

    }


    // Mode 2: Trim and FastQC on trimmed reads

    else if(executionMode == 2){

        log.info "=========================================="
        log.info "=========================================="
        log.info "                  MODE 2                  "
        log.info "           Trim reads + FastQC            "
        log.info "=========================================="
        log.info "=========================================="

        adapters = file(params.adapters, checkIfExists: true)

        // Trim reads
        trim = trim_reads(reads_ch, adapters)

        // FastQC on trimmed reads
        fastqc_trimmed_reads(trim.reads)

    }


    // Mode 3: Neoantigen analysis

    else if(executionMode == 3){

        log.info "=========================================="
        log.info "=========================================="
        log.info "                  MODE 3                  "
        log.info "   Neoantigen analysis -- pipeline_7      "
        log.info "   one run, six consensus branches P1-P6  "
        log.info "=========================================="
        log.info "=========================================="

        // the freeing itself is done by tools/hollow_intermediates.py, started by the launch script
        if (params.keep_intermediates.toString().toBoolean()) {
            log.info "📦 keep_intermediates = true: intermediate FASTQ / BAM files stay in the work dir"
        } else {
            log.info "🧹 keep_intermediates = false: intermediate FASTQ / BAM files are freed by tools/hollow_intermediates.py -- only when started through tools/launch_template.sh"
        }

        /*
         * DeepSomatic, NeuSomatic and VEP exist only as container images (conda = null for
         * them in nextflow.config). Without a container engine Nextflow runs their scripts on
         * the host, where they fail with "command not found" -- hours into the run, after
         * alignment and BQSR. Docker is the default profile now, so this
         * fires only when a profile that turns containers off is chosen (e.g. -profile conda).
         * Stub runs need no tools and are exempt.
         */
        if (!workflow.containerEngine && !workflow.stubRun) {
            error """
                Mode 3 needs a container engine: DeepSomatic, NeuSomatic and VEP run only from containers.
                Relaunch with -profile docker (the default when no -profile is given), -profile apptainer or -profile singularity.
                """.stripIndent()
        }

        /*
         * Reference files for mode 3.
         * star_index / bwa_index are deliberately NOT bound here: local variables of
         * those names previously shadowed the imported star_index and bwa_index
         * PROCESSES, which are called further down.
         */
        reference       = file(params.reference,     checkIfExists: true)
        adapters        = file(params.adapters,      checkIfExists: true)
        gtf             = file(params.gtf,           checkIfExists: true)
        known_snps      = file(params.known_snps,    checkIfExists: true)
        known_indels    = file(params.known_indels,  checkIfExists: true)


        // Trim reads
        trim = trim_reads(reads_ch, adapters)

        // Separate trimmed reads by sample type
        tumor_rna_trimmed_ch  = trim.reads.filter { sample_type, _sample_id, _reads -> sample_type == 'tumor_rna' }
        tumor_dna_trimmed_ch  = trim.reads.filter { sample_type, _sample_id, _reads -> sample_type == 'tumor_dna' }
        normal_dna_trimmed_ch = trim.reads.filter { sample_type, _sample_id, _reads -> sample_type == 'normal_dna' }


        /*
         * STAR index -- storeDir cached, so this is built on the first run and
         * skipped on every run after. No flag to set.
         */
        star_index_files = star_index(reference, gtf)


        // Align RNA reads
        tumor_rna_aligned_ch  = star_align_reads(tumor_rna_trimmed_ch, star_index_files)


        /*
         * BWA index -- storeDir cached, same as STAR.
         * bwa_index emits only the sidecar files; they are paired back up with
         * the reference here so bwa mem receives the fasta PREFIX plus its
         * sidecars staged side by side.
         */
        bwa_index_files = bwa_index(reference)
                              .map { idx -> tuple(reference, idx) }
                              .first()


        // Align DNA reads
        tumor_dna_aligned_ch  = bwa_tumor(tumor_dna_trimmed_ch, bwa_index_files)
        normal_dna_aligned_ch = bwa_normal(normal_dna_trimmed_ch, bwa_index_files)


        /*
         * Combine all bam files. mix, not concat: concat emits nothing from the DNA
         * channels until the RNA channel has CLOSED, so every DNA dedup would wait for all STAR runs.
         * Order is irrelevant here: one task per sample, each item
         * carries (type, id), and every later gather is a toSortedList.
         */
        all_bam_ch = tumor_rna_aligned_ch.mix(tumor_dna_aligned_ch, normal_dna_aligned_ch)


        // Remove Duplicates
        dedup = remove_duplicate(all_bam_ch)   // .bam = (type, id, bam, bai), .metrics


        /*
         * Reference sidecars (.fai, .dict) and the known-sites indices are
         * built ONCE here, not inside every per-sample BQSR task.
         * .first() turns each into a value channel so it can be consumed by
         * many downstream processes without being exhausted.
         */
        ref_prep = prepare_reference(reference, known_snps, known_indels)

        reference_bundle    = ref_prep.ref_idx.map { fai, dict -> tuple(reference, fai, dict) }.first()
        known_snps_bundle   = ref_prep.snps_idx.map   { idx -> tuple(known_snps, idx) }.first()
        known_indels_bundle = ref_prep.indels_idx.map { idx -> tuple(known_indels, idx) }.first()


        /*
         * Capture targets. params.target_bed set -> prepare_target_bed builds the
         * padded, merged, reference-matched BED once, and EVERY caller is restricted to it
         * (Mutect2 -L, Strelka2 --callRegions, DeepSomatic --regions, NeuSomatic region BED,
         * MuSE filtered afterwards). null -> [] : every caller scans the whole genome.
         * target_files is a value channel: (targets.bed, targets.bed.gz, targets.bed.gz.tbi) or [].
         */
        if (params.target_bed) {
            log.info "🎯 Target regions: ${params.target_bed} (+${params.target_padding} bp padding) -- all five callers restricted to them"
            // all inputs are values, so the output is already a value channel, reused by every caller task
            target_files = prepare_target_bed(file(params.target_bed, checkIfExists: true), reference_bundle)
        } else {
            log.info "🌐 No target_bed: the callers scan the whole genome"
            target_files = channel.value([])
        }

        /*
         * Mutect2 somatic resources: germline resource (af-only gnomAD) and panel
         * of normals, each with its .tbi next to it. null -> not used (mouse). Checked at launch.
         */
        def m2_resource_files = []
        if (params.germline_resource) {
            m2_resource_files += [ file(params.germline_resource, checkIfExists: true),
                                   file("${params.germline_resource}.tbi", checkIfExists: true) ]
            log.info "✅ Mutect2 germline resource: ${params.germline_resource}"
        }
        if (params.panel_of_normals) {
            m2_resource_files += [ file(params.panel_of_normals, checkIfExists: true),
                                   file("${params.panel_of_normals}.tbi", checkIfExists: true) ]
            log.info "✅ Mutect2 panel of normals: ${params.panel_of_normals}"
        }
        m2_resources = channel.value(m2_resource_files)


        /*
         * RNA must pass through GATK SplitNCigarReads before any GATK-based
         * step: STAR emits spliced alignments with N in the CIGAR, which the
         * variant callers cannot handle. DNA goes straight through.
         */
        rna_dedup_ch = dedup.bam.filter { sample_type, _id, _bam, _bai -> sample_type == 'tumor_rna' }
        dna_dedup_ch = dedup.bam.filter { sample_type, _id, _bam, _bai -> sample_type != 'tumor_rna' }

        rna_split_ch = split_n_cigar(rna_dedup_ch, reference_bundle)

        pre_bqsr_ch = rna_split_ch.mix(dna_dedup_ch)   // mix, not concat: DNA BQSR does not wait for every RNA SplitNCigarReads


        // Base Quality Score Recalibration
        base_recal = BQSR(pre_bqsr_ch, reference_bundle, known_snps_bundle, known_indels_bundle)


        /*
         * Variant Calling -- FIVE paired somatic callers, each run ONCE per tumour
         * sample (RNA and DNA): Mutect2 (both normals as inputs), and Strelka2,
         * DeepSomatic, NeuSomatic and MuSE (pooled normal). Normals are never
         * called on their own.
         */

        /*
         * Matched normals, gathered once: Mutect2 takes them as a list, and
         * merge_normal_bams pools them for the four single-normal callers.
         *   (type, tumour_id, bam, bai, [normal_ids], [normal_bams], [normal_bais])
         * toSortedList keeps the normal order fixed, so the command line and
         * the task hash -- and therefore -resume -- are reproducible.
         */
        matched_normals = base_recal.recalibrated_bam
            .filter { type, _id, _bam, _bai -> type == 'normal_dna' }
            .map    { _type, id, bam, bai -> tuple(id, bam, bai) }
            .toSortedList { a, b -> a[0] <=> b[0] }
            .map    { normals -> tuple(normals.collect { n -> n[0] }, normals.collect { n -> n[1] }, normals.collect { n -> n[2] }) }

        // every tumour sample, RNA and DNA: split (RNA) + recalibrated BAMs
        tumour_recal = base_recal.recalibrated_bam
            .filter  { type, _id, _bam, _bai -> type in ['tumor_rna', 'tumor_dna'] }

        // Mutect2 -- each tumour against ALL normal DNA BAMs together
        gatk = gatk_mutect2(tumour_recal.combine(matched_normals), reference_bundle, m2_resources, target_files).vcf

        /*
         * Pooled normal. Strelka2, DeepSomatic, NeuSomatic and MuSE each take ONE
         * normal BAM, so the normal replicates are merged once (merge_normal_bams)
         * and the pooled normal is combined onto every tumour.
         */
        pooled_normal = merge_normal_bams( matched_normals.map { _ids, bams, bais -> tuple(bams, bais) } )

        pooled_normal_pairs = tumour_recal.combine(pooled_normal)

        // Strelka2 -- RNA tumours are off-label
        strelka = filter_strelka_vcf( strelka_somatic(pooled_normal_pairs, reference_bundle, target_files) )

        /*
         * DeepSomatic (third caller of branches P1 and P4). Its container has no
         * bcftools, so PASS/SNP filtering and indexing are a separate step.
         */
        deepsomatic = index_deepsomatic_vcf( deepsomatic_call(pooled_normal_pairs, reference_bundle, target_files) )

        /*
         * NeuSomatic (third caller of branches P2 and P5):
         *  - region BED: the whole genome, from the reference .fai, built once
         *  - RNA tumours go through calmd_rna first (NM/MD tags STAR does not
         *    write); DNA tumours (BWA) already carry them. Only NeuSomatic sees
         *    the calmd BAMs.
         */
        // with params.target_bed the region BED is the padded capture targets
        if (params.target_bed) {
            neusomatic_bed = target_files.map { t -> t[0] }
        } else {
            neusomatic_bed = neusomatic_region_bed(reference_bundle)
        }

        rna_calmd = calmd_rna(
            tumour_recal.filter { type, _id, _bam, _bai -> type == 'tumor_rna' },
            reference_bundle
        )

        neusomatic_pairs = rna_calmd
            .mix( tumour_recal.filter { type, _id, _bam, _bai -> type == 'tumor_dna' } )
            .combine(pooled_normal)

        neusomatic = filter_neusomatic_vcf(
            neusomatic_call(neusomatic_pairs, reference_bundle, neusomatic_bed),
            reference_bundle
        )

        /*
         * MuSE (third caller of branches P3 and P6):
         *   DNA tumours: recalibrated BAM, as for the other callers.
         *   RNA tumours: the UNSPLIT deduplicated BAM, recalibrated with that
         *     sample's own BQSR table (apply_bqsr_rna). Only MuSE sees it.
         * The join fails loudly if an RNA sample has no table, or two.
         * sump -D = the BQSR known SNPs (MuSE 2.1.2 segfaults without -D).
         */
        rna_recal_tables = base_recal.table
            .filter { type, _id, _table -> type == 'tumor_rna' }
            .map    { _type, id, table -> tuple(id, table) }

        rna_unsplit_ch = rna_dedup_ch
            .map  { type, id, bam, bai -> tuple(id, type, bam, bai) }
            .join(rna_recal_tables, failOnMismatch: true, failOnDuplicate: true)
            .map  { id, type, bam, bai, table -> tuple(type, id, bam, bai, table) }

        rna_unsplit_recal = apply_bqsr_rna(rna_unsplit_ch, reference_bundle)

        muse_pairs = tumour_recal
            .filter  { type, _id, _bam, _bai -> type == 'tumor_dna' }
            .mix(rna_unsplit_recal)
            .combine(pooled_normal)            // (type, id, bam, bai, 'normal_pooled', bam, bai)

        muse = filter_muse_vcf( muse_call(muse_pairs, reference_bundle, known_snps_bundle).vcf, target_files )

        /*
         * Intersect stage -- per caller, per sample set.
         *
         * Each caller's PASS-SNV VCFs (type, id, vcf, idx) are gathered into ONE
         * item per sample set by tumour_set() above, so intersect_variants runs
         * 5 callers x 2 sets = 10 times. 'gatk' is the Mutect2 arm's name.
         */
        isec_in = tumour_set(gatk, 'gatk', 'rna_dna').mix(
            tumour_set(gatk,        'gatk',        'dna_only'),
            tumour_set(strelka,     'strelka',     'rna_dna'),
            tumour_set(strelka,     'strelka',     'dna_only'),
            tumour_set(deepsomatic, 'deepsomatic', 'rna_dna'),
            tumour_set(deepsomatic, 'deepsomatic', 'dna_only'),
            tumour_set(neusomatic,  'neusomatic',  'rna_dna'),
            tumour_set(neusomatic,  'neusomatic',  'dna_only'),
            tumour_set(muse,        'muse',        'rna_dna'),
            tumour_set(muse,        'muse',        'dna_only')
        )

        isec = intersect_variants(isec_in)      // (mode, caller, vcf, idx) x 10

        /*
         * Consensus branches.
         *   [ branch name, third caller, sample set ]
         * Each branch takes Mutect2 + Strelka2 + its third caller from its sample
         * set, ALWAYS in that order: consensus_callers turns bcftools' per-file
         * 0/1 string into caller names by position.
         *
         * The 10 intersect results are collected first (toList) and each branch
         * picks its three by name, so a missing result is an error here rather
         * than a branch that silently never runs.
         */
        def branch_defs = [
            ['P1_deepsomatic_rna_dna',  'deepsomatic', 'rna_dna'],
            ['P2_neusomatic_rna_dna',   'neusomatic',  'rna_dna'],
            ['P3_muse_rna_dna',         'muse',        'rna_dna'],
            ['P4_deepsomatic_dna_only', 'deepsomatic', 'dna_only'],
            ['P5_neusomatic_dna_only',  'neusomatic',  'dna_only'],
            ['P6_muse_dna_only',        'muse',        'dna_only']
        ]

        consensus_in = isec.toList().flatMap { rows ->
            branch_defs.collect { bd ->
                def names  = ['gatk', 'strelka', bd[1]]
                def picked = names.collect { c -> rows.find { r -> r[0] == bd[2] && r[1] == c } }
                if (picked.any { p -> p == null }) error "Branch ${bd[0]}: missing an intersect result for ${names} in sample set '${bd[2]}'"
                tuple(bd[0], names, picked.collect { p -> p[2] }, picked.collect { p -> p[3] })
            }
        }

        // .unanimous = called by all; .voted = >= consensus_min_callers; .table = who called what
        consensus = consensus_callers(consensus_in, reference_bundle)


        /*
         * VEP cache -- hybrid.
         *
         *  - params.vep_cache SET   -> use that directory as-is. Covers caches
         *    you installed yourself, including read-only site-wide copies on
         *    HPC, which storeDir could never write into.
         *  - params.vep_cache UNSET -> cache_download fetches it ONCE into
         *    reference_cache via storeDir and every later run reuses it.
         */
        def vep_opts = vep_options(params.species, params.vep_cache_type)
        def vep_subdir = "${vep_opts.cache_dir_name}/${params.vep_cache_version}_${params.genome_version}"

        if (params.vep_cache) {
            def vep_root = file(params.vep_cache, type: 'dir', checkIfExists: true)
            /*
             * Validate the layout NOW, at launch, rather than an hour later
             * inside VEP. --dir_cache must be the directory that CONTAINS the
             * species folder. Pointing one level too high or too low is the
             * commonest mistake.
             */
            if (!file("${vep_root}/${vep_subdir}", type: 'dir').exists()) {
                error """
                    VEP cache layout not recognised.
                      params.vep_cache = ${vep_root}
                      expected         = ${vep_root}/${vep_subdir}
                      found in root    = ${vep_root.list()?.join(', ') ?: '(empty)'}
                    params.vep_cache must be the directory that CONTAINS the
                    '${vep_opts.cache_dir_name}' folder. Check vep_cache_type,
                    vep_cache_version and genome_version match the installed cache.
                    """.stripIndent()
            }
            log.info "✅ Using user-supplied VEP cache: ${vep_root}/${vep_subdir}"
            vep_cache = channel.value(vep_root)
        } else {
            log.info "🧬 VEP cache: ${vep_subdir} -- downloaded on first run into ${params.reference_cache}/vep, reused after"
            vep_cache = cache_download(channel.value(vep_opts)).first()
        }

        // one VEP task per branch, on that branch's voted consensus
        VEP = annotation_VEP(consensus.voted, vep_cache, channel.value(vep_opts))

        /*
         * Expression arm -- cohort level, run ONCE and shared by all branches.
         * Salmon (as nf-core/rnaseq star_salmon).
         * A SECOND STAR run per RNA sample writes the transcriptome BAM without --outSAMmultNmax 1
         * (which the variant-calling run keeps); Salmon quantifies it in alignment mode; salmon_tpm
         * sums transcript TPM to gene_name and writes the all / expressed tables (mean_TPM >=
         * params.tpm_threshold). Resolves reads shared by overlapping / readthrough genes.
         * salmon_reference is storeDir-cached; its inputs are values, so it is a value channel.
         */
        salmon_ref    = salmon_reference(reference, gtf)
        star_q        = star_quant(tumor_rna_trimmed_ch, star_index_files, salmon_ref)
        rna_tx_bams   = star_q.bam
        salmon_q      = salmon_quant(rna_tx_bams, salmon_ref)
        salmon_dirs   = salmon_q.quant
            .map { _id, dir -> dir }
            .toSortedList { a, b -> a.name <=> b.name }     // fixed TPM column order
        tpm = salmon_tpm(salmon_dirs, salmon_ref)

        /*
         * Read support: REF/ALT counts at each branch's consensus sites in ALL
         * recalibrated BAMs (tumour RNA, tumour DNA, normal). One task per branch.
         * Sorted by sample id so the command line -- and -resume -- are reproducible.
         */
        all_recal_bams = base_recal.recalibrated_bam
            .toSortedList { a, b -> a[1] <=> b[1] }
            .map { l -> tuple(l.collect { s -> s[0] }, l.collect { s -> s[1] },
                              l.collect { s -> s[2] }, l.collect { s -> s[3] }) }

        support = read_support(consensus.voted, all_recal_bams, reference_bundle)

        /*
         * Merge variant annotation with expression and read support, per branch.
         * The three per-branch results are joined on the branch name; a branch
         * missing any of them stops the run instead of being skipped.
         *   (branch, vep table, allele depths, sample types, caller-vote table)
         */
        merge_in = VEP.missense
            .join(support,         failOnMismatch: true, failOnDuplicate: true)
            .join(consensus.table, failOnMismatch: true, failOnDuplicate: true)

        /*
         * Sequenza -- HUMAN samples only, always on for them.
         * Each tumour DNA replicate vs the pooled normal (the one DeepSomatic /
         * Strelka2 use) -> purity, ploidy and allele-specific copy number, which the
         * Clonal column uses. Autosomes only (fixed in sequenza_seqz.nf).
         * Mouse runs pass an explicit EMPTY value instead -- an empty channel would
         * stop merge_annotation from running -- and Clonal keeps the diploid
         * tumor_purity test. Sorted by sample id for a reproducible task hash.
         */
        def is_human = params.species.toString().toLowerCase() == 'homo_sapiens'
        if (is_human) {
            sequenza_gc  = sequenza_gc_wiggle(reference)
            sequenza_in  = base_recal.recalibrated_bam
                .filter  { type, _id, _bam, _bai -> type == 'tumor_dna' }
                .combine(pooled_normal)
            sequenza_cnv = sequenza_fit( sequenza_seqz(sequenza_in, reference_bundle, sequenza_gc) ).cnv
                .toSortedList { a, b -> a[0] <=> b[0] }
                .map { l -> tuple(l.collect { r -> r[1] }, l.collect { r -> r[2] }) }
        } else {
            sequenza_cnv = channel.value(tuple([], []))
        }
        merge = merge_annotation(merge_in, tpm.expressed.first(), sequenza_cnv)

        /*
         * Cross-branch comparison tables: PASS counts per caller and sample, sites
         * per branch, the site x branch matrix and the branch overlaps. Inputs are
         * sorted by file name for a reproducible task hash.
         */
        all_consensus_tables = consensus.table
            .map { _branch, table -> table }
            .toSortedList { a, b -> a.name <=> b.name }

        all_caller_vcfs = gatk.mix(strelka, deepsomatic, neusomatic, muse)
            .map { _type, _id, vcf, _idx -> vcf }
            .toSortedList { a, b -> a.name <=> b.name }

        compare_branches(all_consensus_tables, all_caller_vcfs)

        /*
         * MultiQC -- one QC report for the run, from logs and metrics the steps above
         * already write: trimming, STAR (expression run), duplicates, BQSR, Salmon.
         */
        qc_files = trim.log
            .mix(star_q.log,
                 dedup.metrics.map    { _type, _id, metrics -> metrics },
                 base_recal.table.map { _type, _id, table -> table },
                 salmon_q.quant.map   { _id, dir -> dir })
            .collect()
        multiqc(qc_files)

    }

    // Any other value is an error, not a run that does nothing
    else {
        error "params.mode must be 1, 2 or 3 -- got '${params.mode}'"
    }



}
