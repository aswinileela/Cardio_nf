/*
 * Annotation Module — snpEff (GRCh38.99) + ClinVar overlap
 */

// snpEff annotation
process SNPEFF_ANNOTATE {
    tag "${caller}"
    label 'high'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/annotated" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)

    output:
    tuple val(caller), path("cohort.${caller}.annotated.vcf.gz"), path("cohort.${caller}.annotated.vcf.gz.csi"), emit: vcf
    path "snpEff_${caller}_summary.html", emit: summary
    path "snpEff_${caller}_genes.txt",    emit: genes

    script:
    """
    java -Xmx${task.memory.toGiga() - 2}g -jar ${params.snpeff_jar} \\
        -config ${params.snpeff_config} \\
        -v ${params.snpeff_db} \\
        -stats snpEff_${caller}_summary.html \\
        -csvStats snpEff_${caller}_stats.csv \\
        ${vcf} > cohort.${caller}.annotated.vcf 2>snpeff.log

    [[ -s cohort.${caller}.annotated.vcf ]] || { echo "ERROR: snpEff produced no output — check snpeff.log" >&2; cat snpeff.log >&2; exit 1; }
    bgzip -@ ${task.cpus} cohort.${caller}.annotated.vcf
    bcftools index --threads ${task.cpus} --csi cohort.${caller}.annotated.vcf.gz

    # Rename gene stats file
    [ -f snpEff_${caller}_summary.genes.txt ] && \\
        mv snpEff_${caller}_summary.genes.txt snpEff_${caller}_genes.txt || \\
        touch snpEff_${caller}_genes.txt
    """
}

// Extract PASS variants only
process FILTER_PASS {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/annotated" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)

    output:
    tuple val(caller), path("cohort.${caller}.pass.vcf.gz"), path("cohort.${caller}.pass.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools view \\
        --threads ${task.cpus} \\
        --apply-filters PASS \\
        --output-type z \\
        --output cohort.${caller}.pass.vcf.gz \\
        ${vcf}

    bcftools index --threads ${task.cpus} --csi cohort.${caller}.pass.vcf.gz
    """
}

// VCF statistics
process VCF_STATS {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/stats" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)
    path ref
    path ref_fai

    output:
    tuple val(caller), path("${caller}.bcftools.stats.txt"), emit: stats

    script:
    """
    bcftools stats \\
        --threads ${task.cpus} \\
        --fasta-ref ${ref} \\
        ${vcf} > ${caller}.bcftools.stats.txt
    """
}
