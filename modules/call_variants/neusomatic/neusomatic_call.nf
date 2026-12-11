// Module to Call Somatic Variants Using NeuSomatic -- tumour (RNA or DNA) vs pooled matched normal
process neusomatic_call {

    tag "${sample_type}_${tumor_id}_vs_normal"
    label 'process_high'
    publishDir { "${params.outdir}/mode_${params.mode}/variants/neusomatic/${sample_type}" }, mode: 'copy'

    container 'msahraeian/neusomatic:0.2.1'     // pinned in nextflow.config as well

    input:
    tuple val(sample_type), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    tuple path(reference), path(reference_fai), path(reference_dict)
    path(region_bed)

    /*
     * Emits the raw NeuSomatic VCF only: plain text, every scored candidate with
     * FILTER PASS / LowQual / REJECT, no ##contig lines. PASS/SNP filtering,
     * contig header, bgzip and index happen in filter_neusomatic_vcf, in the
     * pipeline's pinned bcftools 1.24 env -- the same filter tool and version as
     * the Strelka2 arm (the NeuSomatic image's own bcftools is 1.9).
     */
    output:
    tuple val(sample_type), val(tumor_id), path("${tumor_id}_vs_normal_neusomatic.vcf")

    script:
    /*
     * Paired, against the pooled normal from merge_normal_bams (--normal_bam takes
     * ONE BAM), like Strelka2. Stand-alone mode: the ensemble models need MuSE,
     * SomaticSniper and VarDict features and would make NeuSomatic depend on the
     * other two callers in the consensus.
     *
     * MODEL -- FIXED, deliberately not a parameter:
     * SEQC-WGS-GT50-SpikeWGS10 (stand-alone), trained on real SEQC-II tumour-normal
     * replicates plus spike-ins, 100T-100N / 10T-100N / 10T-95N, AF 1-100%,
     * ~40x-390x; the authors' recommended model and the best on average across
     * WGS, WES and AmpliSeq in Sahraeian et al. 2022 (Genome Biology 23:12).
     * Every model is human, DNA, BWA-MEM: RNA tumours are OFF-LABEL.
     * The RNA tumour BAM arrives via calmd_rna (NM/MD restored).
     *
     * Preprocess arguments come from params.neusomatic_dna / neusomatic_rna (same
     * values by default, split so RNA can be tuned alone). Supplied here:
     *   --num_threads           NOT --number_threads: the README spells it that
     *                           way, but the scripts only accept --num_threads
     *   --scan_alignments_binary absolute path inside the image; the default
     *                           (../bin/scan_alignments) is relative to the
     *                           caller's working directory and breaks under Nextflow
     * CUDA_VISIBLE_DEVICES is emptied: the image is CPU-only.
     * call.py needs a large /dev/shm for its data loader; the docker profile adds
     * --shm-size (nextflow.config). Singularity uses the host's /dev/shm.
     *
     * "_vs_normal_" in the name matches the other paired callers' outputs.
     */
    def neu_dir     = '/opt/neusomatic/neusomatic'
    def model       = "${neu_dir}/models/NeuSomatic_v0.1.4_standalone_SEQC-WGS-GT50-SpikeWGS10.pth"
    def preprocess  = sample_type == 'tumor_rna' ? params.neusomatic_rna : params.neusomatic_dna
    """
    export CUDA_VISIBLE_DEVICES=

    python ${neu_dir}/python/preprocess.py \\
        --mode call \\
        --reference ${reference} \\
        --region_bed ${region_bed} \\
        --tumor_bam ${tumor_bam} \\
        --normal_bam ${normal_bam} \\
        --work work \\
        ${preprocess} \\
        --num_threads ${task.cpus} \\
        --scan_alignments_binary ${neu_dir}/bin/scan_alignments

    python ${neu_dir}/python/call.py \\
        --candidates_tsv work/dataset/*/candidates*.tsv \\
        --reference ${reference} \\
        --out work \\
        --checkpoint ${model} \\
        ${params.neusomatic_call} \\
        --num_threads ${task.cpus}

    python ${neu_dir}/python/postprocess.py \\
        --reference ${reference} \\
        --tumor_bam ${tumor_bam} \\
        --pred_vcf work/pred.vcf \\
        --candidates_vcf work/work_tumor/filtered_candidates.vcf \\
        --output_vcf ${tumor_id}_vs_normal_neusomatic.vcf \\
        --work work \\
        --num_threads ${task.cpus}
    """

    stub:
    """
    touch ${tumor_id}_vs_normal_neusomatic.vcf
    """
}
