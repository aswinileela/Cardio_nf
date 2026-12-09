/*
 * trim.nf — Read trimming for Illumina reads
 * Uses fastp (recommended) — faster than Trimmomatic, better defaults
 * NOT applied to PacBio HiFi reads (pre-processed, no adapters)
 */

// fastp trimming — Illumina only
process FASTP {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/trimming", mode: params.publish_mode

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.trimmed.r1.fastq.gz"), path("${sample_id}.trimmed.r2.fastq.gz"), emit: trimmed
    path "${sample_id}.fastp.html",  emit: html
    path "${sample_id}.fastp.json",  emit: json

    script:
    """
    fastp \\
        --in1 ${r1} --in2 ${r2} \\
        --out1 ${sample_id}.trimmed.r1.fastq.gz \\
        --out2 ${sample_id}.trimmed.r2.fastq.gz \\
        --html ${sample_id}.fastp.html \\
        --json ${sample_id}.fastp.json \\
        --thread ${task.cpus} \\
        --detect_adapter_for_pe \\
        --qualified_quality_phred 20 \\
        --length_required 50 \\
        --correction \\
        --overrepresentation_analysis \\
        --report_title "${sample_id} — fastp QC" \\
        2>&1 | tee ${sample_id}.fastp.log
    """
}

// fastp for single-end Illumina
process FASTP_SE {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/trimming", mode: params.publish_mode

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}.trimmed.fastq.gz"), emit: trimmed
    path "${sample_id}.fastp.html",  emit: html
    path "${sample_id}.fastp.json",  emit: json

    script:
    """
    fastp \\
        --in1 ${reads} \\
        --out1 ${sample_id}.trimmed.fastq.gz \\
        --html ${sample_id}.fastp.html \\
        --json ${sample_id}.fastp.json \\
        --thread ${task.cpus} \\
        --qualified_quality_phred 20 \\
        --length_required 50 \\
        --overrepresentation_analysis \\
        2>&1 | tee ${sample_id}.fastp.log
    """
}
