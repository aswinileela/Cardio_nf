/*
 * GATK Module — HaplotypeCaller → GenotypeGVCFs → Filtering
 * GATK Best Practice for HiFi long reads
 */

// Per-sample gVCF with HaplotypeCaller
process GATK_HAPLOTYPECALLER {
    tag "${sample_id}"
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk/gvcf", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai
    path ref_dict
    path panel_bed

    output:
    tuple val(sample_id), path("${sample_id}.g.vcf.gz"), path("${sample_id}.g.vcf.gz.tbi"), emit: gvcf

    script:
    def intervals_arg = "-L ${panel_bed}"
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk HaplotypeCaller \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} \\
        -I ${bam} \\
        -O ${sample_id}.g.vcf.gz \\
        -ERC GVCF \\
        --sample-name ${sample_id} \\
        ${params.gatk_hc_extra} \\
        ${intervals_arg} \\
        --native-pair-hmm-threads ${task.cpus} \\
        --tmp-dir ${params.tmp_dir} 2>&1 | tee ${sample_id}.hc.log
    test \${PIPESTATUS[0]} -eq 0

    gatk IndexFeatureFile -I ${sample_id}.g.vcf.gz
    """
}

// Combine gVCFs (for cohort of 50 samples)
process GATK_COMBINEGVCFS {
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk", mode: params.publish_mode

    input:
    path gvcfs
    path tbis
    path ref
    path ref_fai
    path ref_dict
    path panel_bed

    output:
    tuple path("cohort.g.vcf.gz"), path("cohort.g.vcf.gz.tbi"), emit: combined

    script:
    def input_args = gvcfs.collect { "-V ${it}" }.join(' \\\n        ')
    def intervals_arg = "-L ${panel_bed}"
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk CombineGVCFs \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} \\
        ${input_args} \\
        ${intervals_arg} \\
        -O cohort.g.vcf.gz \\
        --tmp-dir ${params.tmp_dir} 2>&1 | tee combinegvcfs.log
    test \${PIPESTATUS[0]} -eq 0

    gatk IndexFeatureFile -I cohort.g.vcf.gz
    """
}

// Joint genotyping
process GATK_GENOTYPEGVCFS {
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk", mode: params.publish_mode

    input:
    tuple path(combined_gvcf), path(tbi)
    path ref
    path ref_fai
    path ref_dict
    path panel_bed

    output:
    tuple path("cohort.raw.vcf.gz"), path("cohort.raw.vcf.gz.tbi"), emit: raw_vcf

    script:
    def intervals_arg = "-L ${panel_bed}"
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk GenotypeGVCFs \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} \\
        -V ${combined_gvcf} \\
        ${intervals_arg} \\
        -O cohort.raw.vcf.gz \\
        --tmp-dir ${params.tmp_dir} 2>&1 | tee genotypegvcfs.log
    test \${PIPESTATUS[0]} -eq 0

    gatk IndexFeatureFile -I cohort.raw.vcf.gz
    """
}

// Hard filter SNPs (recommended for cohorts <30 samples or HiFi data)
process GATK_FILTER_SNPS {
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk", mode: params.publish_mode

    input:
    tuple path(raw_vcf), path(tbi)
    path ref
    path ref_fai
    path ref_dict

    output:
    tuple path("cohort.snps.filtered.vcf.gz"), path("cohort.snps.filtered.vcf.gz.tbi"), emit: snps

    script:
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk SelectVariants \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} -V ${raw_vcf} \\
        --select-type-to-include SNP \\
        -O raw.snps.vcf.gz

    gatk VariantFiltration \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} -V raw.snps.vcf.gz \\
        --filter-expression "QD < ${params.gatk_snp_qd}"  --filter-name "QD${params.gatk_snp_qd}" \\
        --filter-expression "MQ < ${params.gatk_snp_mq}"  --filter-name "MQ${params.gatk_snp_mq}" \\
        --filter-expression "FS > ${params.gatk_snp_fs}"  --filter-name "FS${params.gatk_snp_fs}" \\
        --filter-expression "SOR > 3.0"                   --filter-name "SOR3" \\
        --filter-expression "MQRankSum < -12.5"           --filter-name "MQRankSum-12.5" \\
        --filter-expression "ReadPosRankSum < -8.0"       --filter-name "ReadPosRankSum-8.0" \\
        -O cohort.snps.filtered.vcf.gz 2>&1 | tee filter_snps.log
    test \${PIPESTATUS[0]} -eq 0

    gatk IndexFeatureFile -I cohort.snps.filtered.vcf.gz
    """
}

// Hard filter INDELs
process GATK_FILTER_INDELS {
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk", mode: params.publish_mode

    input:
    tuple path(raw_vcf), path(tbi)
    path ref
    path ref_fai
    path ref_dict

    output:
    tuple path("cohort.indels.filtered.vcf.gz"), path("cohort.indels.filtered.vcf.gz.tbi"), emit: indels

    script:
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk SelectVariants \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} -V ${raw_vcf} \\
        --select-type-to-include INDEL \\
        -O raw.indels.vcf.gz

    gatk VariantFiltration \\
        --java-options '${params.gatk_java_opts}' \\
        -R ${ref} -V raw.indels.vcf.gz \\
        --filter-expression "QD < ${params.gatk_indel_qd}"  --filter-name "QD${params.gatk_indel_qd}" \\
        --filter-expression "FS > ${params.gatk_indel_fs}"  --filter-name "FS${params.gatk_indel_fs}" \\
        --filter-expression "SOR > 10.0"                    --filter-name "SOR10" \\
        --filter-expression "ReadPosRankSum < -20.0"        --filter-name "ReadPosRankSum-20.0" \\
        -O cohort.indels.filtered.vcf.gz 2>&1 | tee filter_indels.log
    test \${PIPESTATUS[0]} -eq 0

    gatk IndexFeatureFile -I cohort.indels.filtered.vcf.gz
    """
}

// Merge filtered SNPs + INDELs
process GATK_MERGE_FILTERED {
    label 'gatk'

    publishDir "${params.outdir}/04_variants/gatk", mode: params.publish_mode

    input:
    tuple path(snps), path(snps_tbi)
    tuple path(indels), path(indels_tbi)
    path ref
    path ref_fai
    path ref_dict

    output:
    tuple path("cohort.gatk.filtered.vcf.gz"), path("cohort.gatk.filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    export JAVA_HOME="\${CONDA_PREFIX}/lib/jvm"
    export PATH="\${CONDA_PREFIX}/lib/jvm/bin:\${CONDA_PREFIX}/bin:\${PATH}"

    gatk MergeVcfs \\
        --java-options '${params.gatk_java_opts}' \\
        -I ${snps} -I ${indels} \\
        -O cohort.gatk.filtered.vcf.gz \\
        --TMP_DIR ${params.tmp_dir} 2>&1 | tee merge_vcfs.log

    gatk IndexFeatureFile -I cohort.gatk.filtered.vcf.gz
    """
}
