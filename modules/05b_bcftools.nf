/*
 * bcftools Module — mpileup → call → filter
 * Best for large cohort calling on HiFi data
 */

// Per-sample bcftools mpileup + call
process BCFTOOLS_CALL {
    tag "${sample_id}"
    label 'call'

    publishDir "${params.outdir}/04_variants/bcftools/per_sample", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai

    output:
    tuple val(sample_id), path("${sample_id}.bcftools.vcf.gz"), path("${sample_id}.bcftools.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools mpileup \\
        --threads ${task.cpus} \\
        --fasta-ref ${ref} \\
        --min-MQ 20 \\
        --min-BQ 20 \\
        --annotate FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,INFO/AD,INFO/ADF,INFO/ADR \\
        --output-type u \\
        ${bam} | \\
    bcftools call \\
        --threads ${task.cpus} \\
        --multiallelic-caller \\
        --variants-only \\
        --output-type z \\
        --output ${sample_id}.bcftools.vcf.gz

    bcftools index --threads ${task.cpus} --csi ${sample_id}.bcftools.vcf.gz
    """
}

// Merge all per-sample bcftools VCFs into cohort VCF
process BCFTOOLS_MERGE {
    label 'call'

    publishDir "${params.outdir}/04_variants/bcftools", mode: params.publish_mode

    input:
    path vcfs
    path csis

    output:
    tuple path("cohort.bcftools.merged.vcf.gz"), path("cohort.bcftools.merged.vcf.gz.csi"), emit: vcf

    script:
    """
    # Build sorted file list
    ls *.bcftools.vcf.gz | sort > vcf_list.txt

    n_vcfs=\$(wc -l < vcf_list.txt)
    if [ "\$n_vcfs" -eq 1 ]; then
        cp \$(cat vcf_list.txt) cohort.bcftools.merged.vcf.gz
    else
        bcftools merge \\
            --threads ${task.cpus} \\
            --file-list vcf_list.txt \\
            --missing-to-ref \\
            --output-type z \\
            --output cohort.bcftools.merged.vcf.gz 2>&1 | tee bcftools_merge.log
        test \${PIPESTATUS[0]} -eq 0
    fi

    bcftools index --threads ${task.cpus} --csi cohort.bcftools.merged.vcf.gz
    """
}

// Filter merged VCF
process BCFTOOLS_FILTER {
    label 'call'

    publishDir "${params.outdir}/04_variants/bcftools", mode: params.publish_mode

    input:
    tuple path(merged_vcf), path(csi)

    output:
    tuple path("cohort.bcftools.filtered.vcf.gz"), path("cohort.bcftools.filtered.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools filter \\
        --threads ${task.cpus} \\
        --include 'QUAL>=20 && INFO/DP>=10' \\
        --soft-filter LowQual \\
        --output-type z \\
        --output cohort.bcftools.filtered.vcf.gz \\
        ${merged_vcf}

    bcftools index --threads ${task.cpus} --csi cohort.bcftools.filtered.vcf.gz
    """
}
