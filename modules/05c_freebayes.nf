/*
 * FreeBayes Module — Bayesian haplotype-based variant calling
 * Particularly good at detecting complex variants in cardiomyopathy genes
 */

// FreeBayes calling on all samples simultaneously (population-aware)
process FREEBAYES_CALL {
    label 'call'
    conda params.conda_env

    publishDir "${params.outdir}/04_variants/freebayes", mode: params.publish_mode

    input:
    path bams         // all BAMs
    path bais         // all BAIs
    path ref
    path ref_fai
    path panel_bed

    output:
    tuple path("cohort.freebayes.raw.vcf.gz"), path("cohort.freebayes.raw.vcf.gz.csi"), emit: raw_vcf

    script:
    def bam_list = bams.collect { it.toString() }.join(' ')
    // Restrict to the cardiomyopathy panel (panel_bed, from MAKE_PANEL_BED — same
    // input GATK/DeepVariant use). Confirmed 2026-07-29/30: unrestricted whole-genome FreeBayes
    // across all 9 samples ran for ~19h and only reached chr1:31.7Mb (~1% of the
    // genome) before crashing — at that rate whole-genome would take ~2-3 months.
    // FreeBayes's Bayesian haplotype algorithm is far more expensive per-site than
    // GATK/bcftools for a multi-sample joint call; whole-genome discovery is
    // already covered by bcftools (which does complete in reasonable time), so
    // there's no need for FreeBayes to also scan the whole genome for this report.
    // NOTE 2026-09-10: this restriction was silently unwired in the cardio_full merge —
    // the old code gated on `params.gatk_intervals`, a config key nothing ever set, so
    // FreeBayes (and GATK/DeepVariant, same bug) had been running genome-wide the whole
    // time. Confirmed hitting the exact ~19h/1%-of-genome failure mode described above.
    // Fixed by taking the panel BED as a real process input (panel_bed, from
    // MAKE_PANEL_BED) instead of an optional param that was never populated.
    def targets_arg = "--targets targets.merged.bed"
    """
    # Write BAM list — match all staged BAMs regardless of naming convention
    ls *.bam 2>/dev/null | sort > bam_list.txt
    [[ -s bam_list.txt ]] || { echo "ERROR: no BAMs staged for FreeBayes" >&2; exit 1; }

    # freebayes processes --targets BED rows sequentially in file order, not by
    # genomic position — it does NOT merge/sort overlapping regions itself.
    # cardio_panel.bed has overlapping entries (e.g. chr14 MYH6/MYH7 overlap by
    # design, since both genes' flanked regions share that locus), which made
    # freebayes emit variants out of position order, breaking `bcftools index`
    # ("Unsorted positions..."). Confirmed 2026-08-02. Sort+merge before use;
    # GATK/DeepVariant handle overlapping intervals fine internally so only
    # FreeBayes needs this pre-processing step.
    sort -k1,1 -k2,2n ${panel_bed} | bedtools merge -i - > targets.merged.bed

    freebayes \\
        --fasta-reference ${ref} \\
        --bam-list bam_list.txt \\
        ${targets_arg} \\
        ${params.freebayes_extra} \\
        --vcf cohort.freebayes.raw.vcf 2>&1 | tee freebayes.log
    test \${PIPESTATUS[0]} -eq 0

    bgzip -@ ${task.cpus} cohort.freebayes.raw.vcf
    bcftools index --threads ${task.cpus} --csi cohort.freebayes.raw.vcf.gz
    """
}

// Filter FreeBayes output
process FREEBAYES_FILTER {
    label 'call'
    conda params.conda_env

    publishDir "${params.outdir}/04_variants/freebayes", mode: params.publish_mode

    input:
    tuple path(raw_vcf), path(csi)

    output:
    tuple path("cohort.freebayes.filtered.vcf.gz"), path("cohort.freebayes.filtered.vcf.gz.csi"), emit: vcf

    script:
    """
    bcftools filter \\
        --threads ${task.cpus} \\
        --include 'QUAL>=20 && INFO/DP>=10' \\
        --soft-filter LowQual \\
        --output-type z \\
        --output cohort.freebayes.filtered.vcf.gz \\
        ${raw_vcf}

    bcftools index --threads ${task.cpus} --csi cohort.freebayes.filtered.vcf.gz
    """
}

// Split multi-allelic sites and normalize
process NORMALIZE_VCF {
    tag "${caller}"
    label 'call'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)
    path ref
    path ref_fai

    output:
    tuple val(caller), path("cohort.${caller}.norm.vcf.gz"), path("cohort.${caller}.norm.vcf.gz.csi"), emit: vcf

    script:
    """
    # Pre-filter non-ACGTN REF alleles before normalization.
    # bcftools norm exits 255 on IUPAC ambiguity codes (B, D, H, V, R, Y...) in REF.
    # These arise in PacBio HiFi VCFs at positions where the reference has N/IUPAC bases.
    bcftools view ${vcf} | \\
        awk '/^#/ || \$4 !~ /[^ACGTNacgtn]/' | \\
        bcftools norm \\
            --threads ${task.cpus} \\
            --fasta-ref ${ref} \\
            --check-ref w \\
            --multiallelics -any \\
            --output-type z \\
            --output cohort.${caller}.norm.vcf.gz

    bcftools index --threads ${task.cpus} --csi cohort.${caller}.norm.vcf.gz
    """
}
