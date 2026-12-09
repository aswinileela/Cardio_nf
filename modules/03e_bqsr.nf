/*
 * bqsr.nf — GATK Base Quality Score Recalibration (BQSR)
 * Required for Illumina reads; NOT applied to PacBio HiFi
 *
 * Why BQSR for Illumina?
 * ─────────────────────────────────────────────────
 * Illumina base quality scores are systematically biased due to:
 *   - Chemistry effects (cycle-specific errors)
 *   - Machine effects (tile/lane artifacts)
 *   - Context effects (dinucleotide-specific errors)
 * BQSR uses known variant sites (dbSNP, Mills indels) to recalibrate
 * quality scores, improving variant calling accuracy by ~5-15%.
 *
 * For PacBio HiFi: error profiles are different (inverted repeats, not
 * systematic), and HiFi CCS already has >99% accuracy per base. BQSR
 * is not part of the PacBio best practice and may degrade performance.
 */

// Step 1: BaseRecalibrator — build recalibration model
process GATK_BASERECALIBRATOR {
    tag "${sample_id}"
    label 'gatk'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai
    path ref_dict
    path dbsnp
    path dbsnp_idx
    path mills
    path mills_idx
    path kg_snps
    path kg_snps_idx

    output:
    tuple val(sample_id), path("${sample_id}.recal.table"), emit: recal_table

    script:
    """
    gatk BaseRecalibrator \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} \\
        -I ${bam} \\
        --known-sites ${dbsnp} \\
        --known-sites ${mills} \\
        --known-sites ${kg_snps} \\
        -O ${sample_id}.recal.table \\
        --tmp-dir ${params.tmp_dir} \\
        2>&1 | tee ${sample_id}.bqsr.log
    """
}

// Step 2: ApplyBQSR — apply the recalibration model
process GATK_APPLYBQSR {
    tag "${sample_id}"
    label 'gatk'

    publishDir "${params.outdir}/02_aligned/bqsr", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple val(sample_id2), path(recal_table)
    path ref
    path ref_fai
    path ref_dict

    output:
    tuple val(sample_id), path("${sample_id}.bqsr.bam"), path("${sample_id}.bqsr.bam.bai"), emit: bam

    script:
    """
    gatk ApplyBQSR \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} \\
        -I ${bam} \\
        --bqsr-recal-file ${recal_table} \\
        -O ${sample_id}.bqsr.bam \\
        --tmp-dir ${params.tmp_dir} \\
        2>&1 | tee ${sample_id}.applybqsr.log

    samtools index -@ ${task.cpus} ${sample_id}.bqsr.bam
    """
}

// AnalyzeCovariates — QC plot for BQSR (optional but recommended)
process GATK_ANALYZECOVARIATES {
    tag "${sample_id}"
    label 'gatk'

    publishDir "${params.outdir}/01_qc/bqsr", mode: params.publish_mode

    input:
    tuple val(sample_id), path(recal_table)

    output:
    path "${sample_id}.bqsr_covariates.pdf", optional: true

    script:
    """
    gatk AnalyzeCovariates \\
        --java-options '${params.gatk_java_opts}' \\
        -bqsr ${recal_table} \\
        -plots ${sample_id}.bqsr_covariates.pdf \\
        2>&1 | tee ${sample_id}.covariates.log || \\
    echo "AnalyzeCovariates skipped (R not available)"
    """
}
