/*
 * acmg.nf — ACMG/AMP 2015 variant classification for cardiomyopathy
 *
 * Classifies variants as: Pathogenic | Likely_pathogenic | VUS | Likely_benign | Benign
 *
 * Criteria implemented (optimised for cardiomyopathy gene panel):
 *   PVS1 — LOF in haploinsufficient/dominant-negative disease gene
 *   PS4  — ClinVar Pathogenic (≥2 stars review status)
 *   PM1  — Mutational hotspot (MYH7 S1 domain, MYBPC3 MyBP-C domains, RBM20 RSRSP)
 *   PM2  — Absent/rare in gnomAD (AF < 0.0001)
 *   PM4  — In-frame indel in non-repeat region
 *   PP2  — Missense in gene with low benign missense rate (MYH7, MYBPC3, TNNT2…)
 *   PP3  — ≥2 computational tools predict damaging (CADD≥20 / SIFT deleterious / PolyPhen damaging)
 *   PP5  — ClinVar LP/P ≥1 star
 *   BA1  — gnomAD AF > 5% (stand-alone benign)
 *   BS1  — gnomAD AF > 1%
 *   BP4  — ≥2 computational tools predict benign
 *   BP6  — ClinVar Benign/Likely benign
 *   BP7  — Synonymous with no predicted splice impact
 *
 * Input:  annotated VCF (snpEff ANN + optional ClinVar CLNSIG + optional gnomAD_AF)
 * Output: per-variant ACMG TSV + summary JSON
 *
 * Note: PM2 requires gnomAD annotation (GNOMAD_ANNOTATE or VEP_ANNOTATE with gnomAD plugin)
 *       PP3/BP4 require VEP_ANNOTATE with CADD + dbNSFP plugins
 *       PS4/PP5/BP6 require CLINVAR_ANNOTATE or VEP --custom ClinVar
 */

process ACMG_CLASSIFY {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/acmg" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf)   // CARDIO_FILTER output; index not needed for sequential read
    path cardio_genes_tsv

    output:
    tuple val(caller), path("${caller}.acmg.tsv"), emit: tsv
    path "${caller}.acmg_summary.json",            emit: summary

    script:
    def maf_pm2 = params.acmg_maf_pathogenic ?: 0.0001
    def maf_ba1 = params.acmg_maf_benign     ?: 0.05
    """
    python3 ${projectDir}/scripts/acmg_classify.py \\
        --vcf ${vcf} \\
        --genes ${cardio_genes_tsv} \\
        --caller ${caller} \\
        --maf-pm2 ${maf_pm2} \\
        --maf-ba1 ${maf_ba1} \\
        --out-tsv ${caller}.acmg.tsv \\
        --out-json ${caller}.acmg_summary.json
    """
}
