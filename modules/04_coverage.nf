/*
 * Coverage Module — mosdepth + samtools flagstat/idxstats
 */

// Genome-wide coverage with mosdepth
process MOSDEPTH {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/03_coverage", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.mosdepth.summary.txt"),      emit: summary
    tuple val(sample_id), path("${sample_id}.mosdepth.global.dist.txt"),   emit: dist
    path "${sample_id}.mosdepth.regions.bed.gz",  optional: true
    path "${sample_id}.per-base.bed.gz",          optional: true

    script:
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --quantize ${params.mosdepth_quantize ?: '0:1:4:120'} \\
        ${sample_id} ${bam}

    # Rename outputs to include sample_id prefix
    [ -f "${sample_id}.mosdepth.summary.txt" ] || cp mosdepth.summary.txt ${sample_id}.mosdepth.summary.txt 2>/dev/null || true
    [ -f "${sample_id}.mosdepth.global.dist.txt" ] || cp mosdepth.global.dist.txt ${sample_id}.mosdepth.global.dist.txt 2>/dev/null || true
    """
}

// Alignment statistics
process FLAGSTAT {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/03_coverage/flagstat", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.flagstat.txt"), emit: stats

    script:
    """
    samtools flagstat -@ ${task.cpus} ${bam} > ${sample_id}.flagstat.txt
    """
}

// Per-chromosome coverage
process IDXSTATS {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/03_coverage/idxstats", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.idxstats.txt"), emit: stats

    script:
    """
    samtools idxstats ${bam} > ${sample_id}.idxstats.txt
    """
}

// Coverage over cardiomyopathy gene panel
process PANEL_COVERAGE {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/03_coverage/panel", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path panel_bed

    output:
    tuple val(sample_id), path("${sample_id}.panel.mosdepth.summary.txt"), emit: summary
    path "${sample_id}.panel.regions.bed.gz"

    script:
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --by ${panel_bed} \\
        --quantize ${params.mosdepth_quantize ?: '0:1:4:120'} \\
        ${sample_id}.panel ${bam}
    """
}
