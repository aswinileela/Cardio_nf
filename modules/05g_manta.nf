/*
 * manta.nf — Manta structural variant calling (Illumina best practice)
 *
 * Why Manta for Illumina SVs?
 * ─────────────────────────────────────────────────
 * Manta is the gold standard for Illumina SV detection:
 *   - Used in GATK Best Practices and DRAGEN pipelines
 *   - Detects: DEL, INS, INV, DUP (tandem/interspersed), TRA
 *   - High sensitivity/specificity for SVs ≥50 bp
 *   - Joint calling across multiple samples
 *   - Generates candidate small indels for GATK HaplotypeCaller
 *
 * For PacBio HiFi: use pbsv + Sniffles2 (see pbmm2_align.nf / sniffles.nf)
 */

// Manta configuration (setup step — creates run scripts)
process MANTA_CONFIGURE {
    tag "${sample_id}"
    label 'low'
    container 'szarate/manta:latest'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai

    output:
    tuple val(sample_id), path("${sample_id}_manta/"), emit: rundir

    script:
    def callable_bed = params.callable_bed ? "--callRegions ${params.callable_bed}" : ""
    """
    configManta.py \\
        --bam ${bam} \\
        --referenceFasta ${ref} \\
        ${callable_bed} \\
        --runDir ${sample_id}_manta \\
        2>&1 | tee ${sample_id}.manta_config.log
    """
}

// Manta run — actual SV calling
process MANTA_RUN {
    tag "${sample_id}"
    label 'high'
    container 'szarate/manta:latest'

    publishDir "${params.outdir}/05_svs/manta", mode: params.publish_mode

    input:
    tuple val(sample_id), path(rundir)

    output:
    tuple val(sample_id), path("${sample_id}.manta.diploidSV.vcf.gz"), path("${sample_id}.manta.diploidSV.vcf.gz.tbi"), emit: sv_vcf
    tuple val(sample_id), path("${sample_id}.manta.candidateSmallIndels.vcf.gz"), emit: small_indels, optional: true

    script:
    """
    ${rundir}/runWorkflow.py -j ${task.cpus} -m local 2>&1 | tee ${sample_id}.manta_run.log

    # Copy outputs with sample prefix
    cp ${rundir}/results/variants/diploidSV.vcf.gz         ${sample_id}.manta.diploidSV.vcf.gz
    cp ${rundir}/results/variants/diploidSV.vcf.gz.tbi     ${sample_id}.manta.diploidSV.vcf.gz.tbi
    cp ${rundir}/results/variants/candidateSmallIndels.vcf.gz ${sample_id}.manta.candidateSmallIndels.vcf.gz 2>/dev/null || true
    """
}

// Merge per-sample Manta VCFs into cohort VCF
process MANTA_MERGE {
    label 'medium'
    container 'szarate/manta:latest'

    publishDir "${params.outdir}/05_svs/manta", mode: params.publish_mode

    input:
    path vcfs
    path tbis

    output:
    tuple path("cohort.manta.merged.vcf.gz"), path("cohort.manta.merged.vcf.gz.tbi"), emit: vcf

    script:
    """
    ls *.manta.diploidSV.vcf.gz | sort > vcf_list.txt

    SURVIVOR merge vcf_list.txt 1000 1 1 1 0 50 cohort.manta.survivor.vcf 2>&1 | tee survivor.log

    bgzip cohort.manta.survivor.vcf
    tabix -p vcf cohort.manta.survivor.vcf.gz

    # Also create simple bcftools merge
    bcftools merge \\
        --file-list vcf_list.txt \\
        --output-type z \\
        --output cohort.manta.merged.vcf.gz \\
        --missing-to-ref 2>/dev/null || \\
    cp cohort.manta.survivor.vcf.gz cohort.manta.merged.vcf.gz

    tabix -p vcf cohort.manta.merged.vcf.gz
    """
}
