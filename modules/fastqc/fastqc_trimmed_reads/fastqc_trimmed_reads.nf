// Module FastQC on Trimmed Reads
process fastqc_trimmed_reads {

    tag "${sample_type}_${sample_id}"
    publishDir "${params.outdir}/mode_${params.mode}/fastqc_reports", mode: 'copy'

    conda "${moduleDir}/fastqc_env.yaml"

    input:
    tuple val(sample_type), val(sample_id), path(reads)

    output:
    tuple val(sample_type), val(sample_id), path("*_fastqc.html"), path("*_fastqc.zip")
    
    script:
    """
    fastqc -t ${task.cpus} ${reads[0]} ${reads[1]} -o .
    """

    stub:
    """
    touch ${sample_id}_1_fastqc.html ${sample_id}_2_fastqc.html
    touch ${sample_id}_1_fastqc.zip  ${sample_id}_2_fastqc.zip
    """
}
