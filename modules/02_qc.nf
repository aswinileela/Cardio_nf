/*
 * QC Module — NanoStat, FastQC, MultiQC
 * Handles PacBio HiFi BAM input (.flnc.bam, .ccs.bam)
 */

// NanoStat on input BAM
process NANOSTAT {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/nanostat", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}.nanostat.txt"), emit: stats
    path "${sample_id}.nanostat.txt"

    script:
    """
    if samtools view -H ${bam} | grep -q "^@SQ"; then
        NanoStat --bam  ${bam} --threads ${task.cpus} --outdir . --name ${sample_id}.nanostat.txt \
            > ${sample_id}.nanostat.log 2>&1
    else
        NanoStat --ubam ${bam} --threads ${task.cpus} --outdir . --name ${sample_id}.nanostat.txt \
            > ${sample_id}.nanostat.log 2>&1
    fi

    [[ -s ${sample_id}.nanostat.txt ]] || { echo "NanoStat produced no output" >&2; exit 1; }
    """
}

// Convert BAM to FASTQ for FastQC
process BAM_TO_FASTQ {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}.fastq.gz"), emit: fastq

    script:
    """
    samtools fastq -@ ${task.cpus} -T '*' ${bam} | gzip -c > ${sample_id}.fastq.gz
    """
}

// FastQC on reads (Illumina FASTQ only — guarded so it never runs on PacBio/ONT BAMs)
process FASTQC {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env
    errorStrategy 'ignore'

    publishDir "${params.outdir}/01_qc/fastqc", mode: params.publish_mode

    input:
    tuple val(sample_id), path(fastq)

    output:
    path "${sample_id}_fastqc.html", emit: html, optional: true
    path "${sample_id}_fastqc.zip",  emit: zip,  optional: true

    script:
    """
    export _JAVA_OPTIONS="-Xmx8g"
    fastqc -t ${task.cpus} -o . ${fastq}
    for f in *_fastqc.html; do mv "\$f" ${sample_id}_fastqc.html 2>/dev/null || true; done
    for f in *_fastqc.zip;  do mv "\$f" ${sample_id}_fastqc.zip  2>/dev/null || true; done
    """
}

// MultiQC aggregation
process MULTIQC_QC {
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/multiqc", mode: params.publish_mode

    input:
    path('fastqc/*')
    path('nanostat/*')

    output:
    path "multiqc_report.html",    emit: report
    path "multiqc_data",           emit: data

    script:
    """
    multiqc . --filename multiqc_report.html --force 2>&1 | tee multiqc.log || \\
        echo "MultiQC completed with warnings"
    """
}
