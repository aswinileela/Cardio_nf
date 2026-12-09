/*
 * Structural Variant Module — Sniffles2
 * Long-read SV detection ideal for detecting large deletions/duplications
 * in cardiomyopathy genes (esp. TTN, MYH7, MYBPC3)
 */

// Per-sample SNRL file generation (Sniffles2 step 1)
process SNIFFLES2_SAMPLE {
    tag "${sample_id}"
    label 'svs'

    publishDir "${params.outdir}/05_svs/sniffles", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.snrl"), emit: snrl
    tuple val(sample_id), path("${sample_id}.sniffles.sample.vcf.gz"), emit: sample_vcf

    script:
    """
    sniffles \\
        --input ${bam} \\
        --reference ${ref} \\
        --vcf ${sample_id}.sniffles.sample.vcf.gz \\
        --snf ${sample_id}.snrl \\
        --threads ${task.cpus} \\
        --minsupport ${params.sniffles_min_support} \\
        --minsvlen ${params.sniffles_min_size} \\
        --sample-id ${sample_id} 2>&1 | tee ${sample_id}.sniffles.log
    """
}

// Multi-sample joint SV calling
process SNIFFLES2_COHORT {
    label 'svs'

    publishDir "${params.outdir}/05_svs", mode: params.publish_mode

    input:
    path snrls

    output:
    tuple path("cohort.sniffles.vcf.gz"), path("cohort.sniffles.vcf.gz.tbi"), emit: vcf

    script:
    """
    # Sniffles2 cohort mode requires a .tsv manifest (not a plain .txt list)
    # Format: <path><TAB><sample_id>
    for f in *.snrl; do
        sample="\${f%.snrl}"
        printf '%s\t%s\n' "\$f" "\$sample"
    done > snrl_cohort.tsv

    sniffles \\
        --input snrl_cohort.tsv \\
        --vcf cohort.sniffles.vcf.gz \\
        --threads ${task.cpus} \\
        --minsupport ${params.sniffles_min_support} \\
        --minsvlen ${params.sniffles_min_size} 2>&1 | tee sniffles_cohort.log

    # Index if tabix available
    bcftools index --threads ${task.cpus} --tbi cohort.sniffles.vcf.gz 2>/dev/null || \\
        tabix -p vcf cohort.sniffles.vcf.gz 2>/dev/null || true
    """
}

// Filter SVs in cardiomyopathy gene regions
process SV_CARDIO_FILTER {
    label 'svs'

    publishDir "${params.outdir}/05_svs", mode: params.publish_mode

    input:
    tuple path(sv_vcf), path(sv_idx)
    path panel_bed

    output:
    path "cohort.sniffles.cardio.vcf.gz", emit: cardio_sv_vcf

    script:
    """
    bcftools view \\
        --threads ${task.cpus} \\
        --regions-file ${panel_bed} \\
        --output-type z \\
        --output cohort.sniffles.cardio.vcf.gz \\
        ${sv_vcf} 2>/dev/null || \\
    cp ${sv_vcf} cohort.sniffles.cardio.vcf.gz
    """
}
