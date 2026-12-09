/*
 * vep.nf — Clinical variant annotation module
 *
 * VEP_ANNOTATE     — Full Ensembl VEP with gnomAD, ClinVar, CADD, SpliceAI, dbNSFP plugins
 * CLINVAR_ANNOTATE — bcftools annotate with local ClinVar VCF (lightweight, ~1.5 GB)
 * GNOMAD_ANNOTATE  — bcftools annotate with local gnomAD VCF (adds AF to INFO)
 * MAF_FILTER       — Remove common variants (gnomAD AF ≥ threshold)
 *
 * Configure in config.yml:
 *   run_vep: true              → VEP_ANNOTATE (needs vep_cache_dir, ~50–100 GB)
 *   clinvar_vcf: /path/to/...  → CLINVAR_ANNOTATE (adds CLNSIG, CLNDN, CLNACC)
 *   gnomad_genome_vcf: /path   → GNOMAD_ANNOTATE (adds gnomAD_AF; genome VCF ~700 GB whole, or per-chrom)
 *   gnomad_exome_vcf: /path    → fallback if genome VCF absent (~75 GB)
 *   gnomad_maf_filter: 0.01    → MAF_FILTER threshold (0 = disabled)
 *
 * Minimal clinical setup (no VEP):
 *   download ClinVar: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
 *   download gnomAD:  https://gnomad.broadinstitute.org/downloads (v4 exome is most practical)
 */

// ── Full VEP annotation with plugins ─────────────────────────────────────────
process VEP_ANNOTATE {
    tag "${caller}"
    label 'medium'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/vep" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)
    path ref
    path ref_fai

    output:
    tuple val(caller), path("cohort.${caller}.vep.vcf.gz"), path("cohort.${caller}.vep.vcf.gz.csi"), emit: vcf
    path "vep_${caller}_summary.html", optional: true, emit: summary

    script:
    def cache_dir      = params.vep_cache_dir      ?: ''
    def gnomad_g       = params.gnomad_genome_vcf   ?: ''
    def gnomad_e       = params.gnomad_exome_vcf    ?: ''
    def clinvar_vcf    = params.clinvar_vcf         ?: ''
    def cadd_snvs      = params.cadd_snvs_vcf       ?: ''
    def cadd_indels    = params.cadd_indels_vcf     ?: ''
    def spliceai_snv   = params.spliceai_snv_vcf    ?: ''
    def spliceai_indel = params.spliceai_indel_vcf  ?: ''
    def dbnsfp         = params.dbnsfp_db           ?: ''

    def cache_arg    = cache_dir ? "--cache --dir_cache ${cache_dir} --offline" : '--database'
    // gnomAD genome v4: uses AF, AF_afr, AF_amr, AF_asj, AF_eas, AF_fin, AF_nfe, AF_sas, AF_mid, AF_ami
    def gnomad_g_arg = gnomad_g ? "--plugin gnomADg,file=${gnomad_g},AF,AF_afr,AF_amr,AF_asj,AF_eas,AF_fin,AF_nfe,AF_sas,AF_mid" : ''
    def gnomad_e_arg = gnomad_e ? "--plugin gnomADe,file=${gnomad_e},AF,AF_afr,AF_amr,AF_asj,AF_eas,AF_fin,AF_nfe,AF_sas" : ''
    def cadd_arg     = (cadd_snvs && cadd_indels) ? "--plugin CADD,${cadd_snvs},${cadd_indels}" : \
                        cadd_snvs ? "--plugin CADD,${cadd_snvs}" : ''
    def spliceai_arg = (spliceai_snv && spliceai_indel) ? \
                        "--plugin SpliceAI,snv=${spliceai_snv},indel=${spliceai_indel}" : ''
    def dbnsfp_arg   = dbnsfp ? \
        "--plugin dbNSFP,${dbnsfp},SIFT_score,Polyphen2_HDIV_score,Polyphen2_HVAR_score,REVEL_score,MetaSVM_score,ClinPred_score,LRT_score" : ''
    // VEP ≥110 custom syntax: file=...,short_name=...,format=vcf,...,fields=A%B%C
    def clinvar_arg  = clinvar_vcf ? \
        "--custom file=${clinvar_vcf},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNACC%CLNDISDB" : ''

    """
    vep \\
        --input_file ${vcf} \\
        --output_file cohort.${caller}.vep.vcf \\
        --vcf \\
        --force_overwrite \\
        --assembly GRCh38 \\
        ${cache_arg} \\
        --fork ${task.cpus} \\
        --hgvs \\
        --hgvsg \\
        --symbol \\
        --canonical \\
        --biotype \\
        --numbers \\
        --af \\
        --af_1kg \\
        --af_gnomad \\
        --max_af \\
        --sift b \\
        --polyphen b \\
        --gene_phenotype \\
        --regulatory \\
        --mane \\
        --mane_select \\
        --protein \\
        --uniprot \\
        --pubmed \\
        --domains \\
        --stats_file vep_${caller}_summary.html \\
        ${gnomad_g_arg} \\
        ${gnomad_e_arg} \\
        ${cadd_arg} \\
        ${spliceai_arg} \\
        ${dbnsfp_arg} \\
        ${clinvar_arg}

    bgzip -@ ${task.cpus} cohort.${caller}.vep.vcf
    bcftools index --threads ${task.cpus} --csi cohort.${caller}.vep.vcf.gz
    """
}


// ── ClinVar annotation via bcftools (lightweight, no VEP cache needed) ───────
// Download: wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
//           wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi
process CLINVAR_ANNOTATE {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/annotated" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)

    output:
    tuple val(caller), path("cohort.${caller}.clinvar.vcf.gz"), path("cohort.${caller}.clinvar.vcf.gz.csi"), emit: vcf

    script:
    def clinvar = params.clinvar_vcf
    """
    # Annotate with ClinVar (exact match on CHROM/POS/REF/ALT)
    # Adds: CLNSIG, CLNREVSTAT, CLNDN, CLNHGVS, CLNDISDB to INFO
    bcftools annotate \\
        --threads ${task.cpus} \\
        --annotations ${clinvar} \\
        --columns 'INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN,INFO/CLNHGVS,INFO/CLNDISDB' \\
        --output-type z \\
        --output cohort.${caller}.clinvar.vcf.gz \\
        ${vcf}

    bcftools index --threads ${task.cpus} --csi cohort.${caller}.clinvar.vcf.gz
    """
}


// ── gnomAD allele frequency annotation via bcftools ──────────────────────────
// Download exome VCF (most practical, ~75 GB):
//   https://gnomad.broadinstitute.org/downloads → gnomAD v4.1 → Exomes → VCF per chromosome
// Download genome VCF per chromosome for targeted annotation:
//   gnomad.genomes.v4.1.sites.chrN.vcf.bgz (large: ~700 GB total)
// Tip: for cardio gene panel, extract just the cardio regions first:
//   bcftools view gnomad.exomes.vcf.gz --regions-file cardio_panel.bed -O z -o gnomad_cardio.vcf.gz
process GNOMAD_ANNOTATE {
    tag "${caller}"
    label 'medium'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/annotated" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)

    output:
    tuple val(caller), path("cohort.${caller}.gnomad.vcf.gz"), path("cohort.${caller}.gnomad.vcf.gz.csi"), emit: vcf

    script:
    def gnomad = params.gnomad_genome_vcf ?: params.gnomad_exome_vcf
    """
    # Annotate with gnomAD allele frequencies
    # Renames AF → gnomAD_AF to avoid overwriting sample-level AF
    # Also adds ancestry-specific AFs: gnomAD_AF_afr, _eas, _nfe, _sas, _amr, _asj
    bcftools annotate \\
        --threads ${task.cpus} \\
        --annotations ${gnomad} \\
        --columns 'INFO/gnomAD_AF:=INFO/AF,INFO/gnomAD_AF_afr:=INFO/AF_afr,INFO/gnomAD_AF_eas:=INFO/AF_eas,INFO/gnomAD_AF_nfe:=INFO/AF_nfe,INFO/gnomAD_AF_sas:=INFO/AF_sas,INFO/gnomAD_AF_amr:=INFO/AF_amr,INFO/gnomAD_AF_asj:=INFO/AF_asj,INFO/gnomAD_AF_mid:=INFO/AF_mid' \\
        --output-type z \\
        --output cohort.${caller}.gnomad.vcf.gz \\
        ${vcf} 2>/dev/null || \\
    bcftools annotate \\
        --threads ${task.cpus} \\
        --annotations ${gnomad} \\
        --columns 'INFO/gnomAD_AF:=INFO/AF' \\
        --output-type z \\
        --output cohort.${caller}.gnomad.vcf.gz \\
        ${vcf}

    bcftools index --threads ${task.cpus} --csi cohort.${caller}.gnomad.vcf.gz
    """
}


// ── gnomAD MAF filter — remove common variants ───────────────────────────────
// Retains variants where gnomAD AF < threshold OR gnomAD AF is absent
// gnomad_maf_filter: 0.01 (1%) removes well-characterised common variants
// Set to 0.001 (0.1%) for stricter filtering; 0.05 for BA1-only removal
process MAF_FILTER {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/annotated" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)

    output:
    tuple val(caller), path("cohort.${caller}.maf_filtered.vcf.gz"), path("cohort.${caller}.maf_filtered.vcf.gz.csi"), emit: vcf
    path "${caller}.maf_filter_stats.txt", emit: stats

    script:
    def threshold = params.gnomad_maf_filter ?: 0.01
    """
    BEFORE=\$(bcftools view -H ${vcf} | wc -l)

    # Exclude variants with gnomAD_AF >= threshold
    # bcftools: missing INFO/gnomAD_AF evaluates as FALSE in -e, so those are KEPT
    bcftools view \\
        --threads ${task.cpus} \\
        --exclude 'INFO/gnomAD_AF[0] >= ${threshold}' \\
        --output-type z \\
        --output cohort.${caller}.maf_filtered.vcf.gz \\
        ${vcf}

    bcftools index --threads ${task.cpus} --csi cohort.${caller}.maf_filtered.vcf.gz

    AFTER=\$(bcftools view -H cohort.${caller}.maf_filtered.vcf.gz | wc -l)
    REMOVED=\$(( BEFORE - AFTER ))

    {
        echo "Caller: ${caller}"
        echo "gnomAD MAF filter: AF < ${threshold}"
        echo "Before: \${BEFORE} variants"
        echo "After:  \${AFTER} variants"
        echo "Removed: \${REMOVED} common variants (gnomAD AF >= ${threshold})"
    } > ${caller}.maf_filter_stats.txt

    echo "MAF filter [${caller}]: \${BEFORE} → \${AFTER} (removed \${REMOVED} common variants, AF≥${threshold})"
    """
}
