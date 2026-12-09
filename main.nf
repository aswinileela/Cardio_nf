#!/usr/bin/env nextflow
/*
 * IJN Cardiomyopathy & Cardiometabolic WGS Pipeline — cardio_nf v1.0.0
 * ─────────────────────────────────────────────────────────────────────
 * National Heart Institute (IJN) · Monash University Malaysia
 *
 * Gene panel: CardiacGeneAtlas (1,162 genes, configurable tiers & panels)
 * No AI/LLM components — pure deterministic Nextflow pipeline.
 *
 * Platforms:
 *   PacBio HiFi  → pbmm2 · GATK · bcftools · FreeBayes · DeepVariant(PACBIO)
 *                  SVs: Sniffles2 + pbsv · Optional: HiFi-human-WGS-WDL
 *   Illumina      → fastp · BWA-MEM2 · BQSR · GATK · bcftools · FreeBayes
 *                  DeepVariant(WGS) · SVs: Manta · CNVs: CNVkit
 *   ONT           → minimap2 · Clair3 · GATK · bcftools · FreeBayes
 *                  DeepVariant(ONT) · SVs: Sniffles2 · CNVs: Spectre
 *
 * Reference:    GRCh38.p14 no-alt analysis set
 * Annotation:   snpEff GRCh38.99 · ClinVar · gnomAD v4 · VEP (optional)
 *               ACMG/AMP 2015 pathogenicity classification
 * Report:       HTML (Bootstrap 5 + Plotly) · Word (.docx) · R figures + tables
 *
 * Usage:
 *   nextflow run main.nf -profile local -params-file config.yml -resume
 */

nextflow.enable.dsl = 2

// ── Module imports ─────────────────────────────────────────────────────────────
// Input detection and format conversion
include { INPUT_TO_FASTQ; VALIDATE_BAM }                                  from './modules/01_input_check'

// QC
include { NANOSTAT; BAM_TO_FASTQ; FASTQC; MULTIQC_QC }                    from './modules/02_qc'

// PacBio alignment (pbmm2 — designed for HiFi reads, BAM-native)
include { PBMM2_ALIGN; PBMM2_ALIGN_FASTQ;
          PACBIO_ADAPTER_TRIM;
          PBSV_DISCOVER; PBSV_CALL }                                       from './modules/03a_pbmm2_align'

// ONT alignment (minimap2 map-ont / lr:hq — never pbmm2 or BWA-MEM2)
include { MINIMAP2_ONT; PORECHOP }                                         from './modules/03c_ont_align'

// Clair3 ONT-specific variant calling
include { CLAIR3_CALL; CLAIR3_MERGE }                                      from './modules/05e_clair3'

// Illumina trimming (fastp — Illumina only, never PacBio)
include { FASTP; FASTP_SE }                                                from './modules/02_trim'

// Illumina alignment (BWA-MEM2 — Illumina short reads 100-300 bp only)
include { BWAMEM2_ALIGN; GATK_MARKDUP_ILLUMINA }                          from './modules/03b_bwamem2_align'

// BQSR — Illumina best practice (not applied to PacBio HiFi)
include { GATK_BASERECALIBRATOR; GATK_APPLYBQSR }                         from './modules/03e_bqsr'

// Coverage
include { MOSDEPTH; FLAGSTAT; IDXSTATS; PANEL_COVERAGE }                  from './modules/04_coverage'

// GATK HaplotypeCaller (joint gVCF workflow)
include { GATK_HAPLOTYPECALLER; GATK_COMBINEGVCFS;
          GATK_GENOTYPEGVCFS; GATK_FILTER_SNPS;
          GATK_FILTER_INDELS; GATK_MERGE_FILTERED }                        from './modules/05a_gatk'

// bcftools mpileup/call
include { BCFTOOLS_CALL; BCFTOOLS_MERGE; BCFTOOLS_FILTER }                 from './modules/05b_bcftools'

// FreeBayes Bayesian caller
include { FREEBAYES_CALL; FREEBAYES_FILTER }                               from './modules/05c_freebayes'

// VCF normalisation (aliased for each caller to allow parallel execution)
include { NORMALIZE_VCF as NORMALIZE_GATK }                                from './modules/05c_freebayes'
include { NORMALIZE_VCF as NORMALIZE_BCF }                                 from './modules/05c_freebayes'
include { NORMALIZE_VCF as NORMALIZE_FB }                                  from './modules/05c_freebayes'
include { NORMALIZE_VCF as NORMALIZE_DV }                                  from './modules/05c_freebayes'
include { NORMALIZE_VCF as NORMALIZE_C3 }                                  from './modules/05c_freebayes'

// DeepVariant (requires Docker; graceful fallback if unavailable)
include { DEEPVARIANT; GLNEXUS_JOINT_CALL }                                from './modules/05d_deepvariant'

// Structural variants — PacBio
include { SNIFFLES2_SAMPLE; SNIFFLES2_COHORT; SV_CARDIO_FILTER }           from './modules/05f_sniffles'

// Structural variants — Illumina
include { MANTA_CONFIGURE; MANTA_RUN; MANTA_MERGE }                        from './modules/05g_manta'

// pbWDL — full PacBio HiFi-human-WGS-WDL pipeline (optional)
include { PBWDL_RUN; PBWDL_MERGE_RESULTS }                                 from './modules/05h_pbwdl'

// Annotation
include { SNPEFF_ANNOTATE as SNPEFF_GATK }                                 from './modules/06a_annotate'
include { SNPEFF_ANNOTATE as SNPEFF_BCF }                                  from './modules/06a_annotate'
include { SNPEFF_ANNOTATE as SNPEFF_FB }                                   from './modules/06a_annotate'
include { SNPEFF_ANNOTATE as SNPEFF_DV }                                   from './modules/06a_annotate'
include { FILTER_PASS as PASS_GATK;  VCF_STATS as STATS_GATK }            from './modules/06a_annotate'
include { FILTER_PASS as PASS_BCF;   VCF_STATS as STATS_BCF }             from './modules/06a_annotate'
include { FILTER_PASS as PASS_FB;    VCF_STATS as STATS_FB }              from './modules/06a_annotate'
include { FILTER_PASS as PASS_DV;    VCF_STATS as STATS_DV }              from './modules/06a_annotate'
include { SNPEFF_ANNOTATE as SNPEFF_C3 }                                   from './modules/06a_annotate'
include { FILTER_PASS as PASS_C3;    VCF_STATS as STATS_C3 }              from './modules/06a_annotate'

// CardiacGeneAtlas panel filtering and TSV export
include { MAKE_PANEL_BED }                                                  from './modules/08_cardio'
include { CARDIO_FILTER as CARDIO_GATK }                                   from './modules/08_cardio'
include { CARDIO_FILTER as CARDIO_BCF }                                    from './modules/08_cardio'
include { CARDIO_FILTER as CARDIO_FB }                                     from './modules/08_cardio'
include { CARDIO_FILTER as CARDIO_DV }                                     from './modules/08_cardio'
include { CARDIO_VCF_TO_TSV as TSV_GATK }                                  from './modules/08_cardio'
include { CARDIO_VCF_TO_TSV as TSV_BCF }                                   from './modules/08_cardio'
include { CARDIO_VCF_TO_TSV as TSV_FB }                                    from './modules/08_cardio'
include { CARDIO_VCF_TO_TSV as TSV_DV }                                    from './modules/08_cardio'
include { CARDIO_FILTER as CARDIO_C3 }                                     from './modules/08_cardio'
include { CARDIO_VCF_TO_TSV as TSV_C3 }                                    from './modules/08_cardio'

// ── Clinical annotation (Phase 3) — one alias per caller ──────────────────────
// VEP full annotation (optional — requires Ensembl cache ~50-100 GB)
include { VEP_ANNOTATE as VEP_GATK;      CLINVAR_ANNOTATE as CLINVAR_GATK;
          GNOMAD_ANNOTATE as GNOMAD_GATK; MAF_FILTER as MAF_GATK }       from './modules/06b_vep'
include { VEP_ANNOTATE as VEP_BCF;       CLINVAR_ANNOTATE as CLINVAR_BCF;
          GNOMAD_ANNOTATE as GNOMAD_BCF;  MAF_FILTER as MAF_BCF }        from './modules/06b_vep'
include { VEP_ANNOTATE as VEP_FB;        CLINVAR_ANNOTATE as CLINVAR_FB;
          GNOMAD_ANNOTATE as GNOMAD_FB;   MAF_FILTER as MAF_FB }         from './modules/06b_vep'
include { VEP_ANNOTATE as VEP_DV;        CLINVAR_ANNOTATE as CLINVAR_DV;
          GNOMAD_ANNOTATE as GNOMAD_DV;   MAF_FILTER as MAF_DV }         from './modules/06b_vep'
include { VEP_ANNOTATE as VEP_C3;        CLINVAR_ANNOTATE as CLINVAR_C3;
          GNOMAD_ANNOTATE as GNOMAD_C3;   MAF_FILTER as MAF_C3 }         from './modules/06b_vep'

// ACMG/AMP 2015 pathogenicity classification (one alias per caller)
include { ACMG_CLASSIFY as ACMG_GATK }   from './modules/07_acmg'
include { ACMG_CLASSIFY as ACMG_BCF }    from './modules/07_acmg'
include { ACMG_CLASSIFY as ACMG_FB }     from './modules/07_acmg'
include { ACMG_CLASSIFY as ACMG_DV }     from './modules/07_acmg'
include { ACMG_CLASSIFY as ACMG_C3 }     from './modules/07_acmg'

// CNV analysis — Illumina (CNVkit) and ONT (Spectre)
include { CNVKIT_COHORT_REF; CNVKIT_BATCH; CNVKIT_CARDIO;
          CNVKIT_COHORT_SUMMARY }          from './modules/05i_cnv'
include { SPECTRE_CNV }                    from './modules/05i_cnv'

// ── Report generation (deterministic — no AI/LLM) ───────────────────────────
process GENERATE_REPORT {
    label 'report'

    publishDir "${params.outdir}/07_reports", mode: params.publish_mode

    input:
    val done_list   // waits for all variant callers
    val outdir_path
    val config_path_abs
    val cardio_genes_path

    output:
    path "*.html", optional: true, emit: html
    path "*.docx", optional: true, emit: docx

    script:
    """
    python3 ${projectDir}/scripts/05_report.py \
        --results   ${outdir_path} \
        --config    ${config_path_abs} \
        --cardio    ${cardio_genes_path} \
        --outdir    . 2>&1 | tee report.log

    echo "HTML+Word report complete."
    """
}

// ── R figure and table generation ────────────────────────────────────────────
process GENERATE_R_FIGURES {
    label 'rplots'

    publishDir "${params.outdir}", mode: params.publish_mode

    input:
    val done_list   // waits for all variant callers
    val outdir_path

    output:
    path "01_qc/figures/*.{png,pdf}",                   optional: true, emit: qc_figs
    path "04_variants/consensus/figures/*.{png,pdf}",   optional: true, emit: var_figs
    path "07_reports/cardio/figures/*.{png,pdf}",       optional: true, emit: cardio_figs
    path "07_reports/*.xlsx",                           optional: true, emit: tables

    script:
    """
    # QC plots (Figure 1–6)
    Rscript ${projectDir}/scripts/R/01_qc_plots.R ${outdir_path} 2>&1 | tee R_qc.log || \
        echo "WARNING: QC R plots had issues — check R_qc.log"

    # Variant calling summary (Figure 7–10)
    Rscript ${projectDir}/scripts/R/02_variant_plots.R ${outdir_path} 2>&1 | tee R_variant.log || \
        echo "WARNING: Variant R plots had issues — check R_variant.log"

    # CardiacGeneAtlas analysis plots (Figure 11–15)
    Rscript ${projectDir}/scripts/R/03_cardio_plots.R ${outdir_path} ${projectDir}/assets/cardiac_pipeline_gene_table.tsv 2>&1 | tee R_cardio.log || \
        echo "WARNING: Cardio R plots had issues — check R_cardio.log"

    # Supplementary tables (Excel)
    Rscript ${projectDir}/scripts/R/04_tables.R ${outdir_path} ${projectDir}/assets/cardiac_pipeline_gene_table.tsv ${projectDir}/config.yml 2>&1 | tee R_tables.log || \
        echo "WARNING: R tables had issues — check R_tables.log"

    echo "R figures and tables complete."
    """
}

// ── Helper: discover samples from input directory ─────────────────────────────
def buildSampleList(input_dir, platform) {
    def samples = []
    def dir     = file(input_dir)

    if (!dir.exists()) {
        error "Input directory not found: ${input_dir}"
    }

    // Platform-specific preferred extensions (ordered by preference)
    def ext_priority
    if (platform == 'pacbio') {
        ext_priority = ['.flnc.bam', '.ccs.bam', '.hifi_reads.bam', '.bam',
                        '.fastq.gz', '.fq.gz', '.fastq', '.fq', '.fasta.gz', '.fasta']
    } else if (platform == 'ont') {
        ext_priority = ['.bam', '.fastq.gz', '.fq.gz', '.fastq', '.fq',
                        '.fasta.gz', '.fasta']
    } else {
        ext_priority = ['.bam', '.cram', '.fastq.gz', '.fq.gz', '.fastq', '.fq']
    }

    // Layout A: one sub-directory per sample
    dir.eachDir { sample_dir ->
        def sid = sample_dir.name
        def found_file = null
        ext_priority.find { fe ->
            def candidates = sample_dir.listFiles()?.findAll { f -> f.name.endsWith(fe) }
            if (candidates) { found_file = candidates.sort().first(); return true }
            return false
        }
        if (found_file) {
            samples << tuple(sid, found_file.toString(), 'unknown')
        }
    }

    // Layout B: flat directory (all files in one folder)
    if (!samples) {
        ext_priority.find { fe ->
            def files = dir.listFiles()?.findAll { f -> f.name.endsWith(fe) }
            if (files) {
                files.sort().each { f ->
                    def sid = f.name
                    ['.flnc.bam', '.ccs.bam', '.hifi_reads.bam', '.bam', '.cram',
                     '.fastq.gz', '.fq.gz', '.fastq', '.fq', '.fasta.gz', '.fasta'].each { s ->
                        sid = sid.replace(s, '')
                    }
                    samples << tuple(sid, f.toString(), 'unknown')
                }
                return true
            }
            return false
        }
    }

    if (!samples) {
        error "No input files found in ${input_dir} for platform '${platform}'.\n" +
              "Expected extensions: ${ext_priority.join(', ')}"
    }

    log.info "Auto-discovered ${samples.size()} samples from ${input_dir} (platform: ${platform})"
    return samples
}

// ── Parameter validation and startup banner ───────────────────────────────────
def validateParams() {
    if (!file(params.ref).exists()) {
        log.warn "Reference genome not found: ${params.ref}"
        log.warn "Run: bash download_databases.sh to download GRCh38.p14"
    }
    if (!['pacbio', 'illumina', 'ont'].contains(params.platform)) {
        error "Invalid platform '${params.platform}'. Must be 'pacbio', 'illumina', or 'ont'."
    }
    if (!file(params.cardio_genes).exists()) {
        error "CardiacGeneAtlas gene table not found: ${params.cardio_genes}"
    }
    if (!['1', '1-2', '1-3'].contains(params.gene_tier)) {
        error "Invalid gene_tier '${params.gene_tier}'. Must be '1', '1-2', or '1-3'."
    }

    def callers = [
        params.run_gatk       ? 'GATK'        : '',
        params.run_bcftools   ? 'bcftools'    : '',
        params.run_freebayes  ? 'FreeBayes'   : '',
        params.run_deepvariant? 'DeepVariant' : '',
        (params.platform in ['pacbio','ont'] && params.run_sniffles) ? 'Sniffles2' : '',
        (params.platform == 'pacbio'   && params.run_pbsv)          ? 'pbsv'      : '',
        (params.platform == 'illumina' && params.run_manta)         ? 'Manta'     : '',
        (params.platform == 'ont'      && params.run_clair3)        ? 'Clair3'    : '',
        (params.platform == 'pacbio'   && params.run_pbwdl)         ? 'pbWDL'     : ''
    ].findAll { it }

    def ann_flags = [
        params.run_vep          ? 'VEP'              : '',
        params.clinvar_vcf      ? 'ClinVar'          : '',
        (params.gnomad_exome_vcf || params.gnomad_genome_vcf) ? 'gnomAD' : '',
        'ACMG',
        params.run_cnvkit       ? 'CNVkit'           : '',
        params.run_spectre      ? 'Spectre'          : '',
    ].findAll { it }

    // Resolve panel names for display
    def panel_names = []
    params.panels.each { p ->
        switch(p.toUpperCase()) {
            case 'A': panel_names << 'Cardiomyopathy'; break
            case 'B': panel_names << 'Congenital/Early-Onset'; break
            case 'C': panel_names << 'Congenital Heart Disease'; break
        }
    }

    log.info """
    ╔═══════════════════════════════════════════════════════════════╗
    ║   IJN Cardiomyopathy & Cardiometabolic WGS Pipeline v1.0     ║
    ║   CardiacGeneAtlas — Pure Nextflow (No AI)                    ║
    ╠═══════════════════════════════════════════════════════════════╣
    ║  Platform  : ${params.platform.padRight(50)}║
    ║  Reference : ${params.ref.take(50).padRight(50)}║
    ║  Input     : ${(params.samplesheet ?: params.input_dir ?: 'not set').take(50).padRight(50)}║
    ║  Output    : ${params.outdir.take(50).padRight(50)}║
    ║  Callers   : ${callers.join(' · ').take(50).padRight(50)}║
    ║  Annotation: ${ann_flags.join(' · ').take(50).padRight(50)}║
    ║  Gene Tier : ${params.gene_tier.padRight(50)}║
    ║  Panels    : ${panel_names.join(' · ').take(50).padRight(50)}║
    ║  Threads   : ${String.valueOf(params.threads).padRight(50)}║
    ╚═══════════════════════════════════════════════════════════════╝
    """.stripIndent()
}

// Resolve relative paths to absolute (critical for Nextflow work dir isolation)
def resolvePipelinePath(String p) {
    if (!p) return p
    return p.startsWith('/') ? p : "${projectDir}/${p}"
}

// ── Main workflow ─────────────────────────────────────────────────────────────
workflow {

    def outdirAbs      = resolvePipelinePath(params.outdir)
    def cardioGenesAbs = resolvePipelinePath(params.cardio_genes)
    def configPathAbs  = resolvePipelinePath(params.config_path)
    def geneBedAbs     = resolvePipelinePath(params.gene_bed)

    validateParams()

    // ── Build input channel: tuple(sample_id, file_path, sex) ─────────────
    def raw_ch
    if (params.samplesheet) {
        raw_ch = Channel.fromPath(params.samplesheet)
            .splitCsv(header: true)
            .map { row ->
                def sex = row.sex ?: params.sample_sex ?: 'unknown'
                tuple(row.sample_id, file(row.file ?: row.bam), sex)
            }
    } else {
        def sample_list = buildSampleList(params.input_dir, params.platform)
        raw_ch = Channel.fromList(sample_list)
            .map { sid, fpath, sex -> tuple(sid, file(fpath), sex) }
    }

    // Strip sex field for modules that only need (sample_id, file)
    def samples_ch = raw_ch.map { sid, f, sex -> tuple(sid, f) }

    // ── Reference files ────────────────────────────────────────────────────
    def ref      = file(params.ref)
    def ref_fai  = file(params.ref_fai)
    def ref_dict = params.ref_dict
        ? file(params.ref_dict)
        : file(params.ref.replaceAll(/\.f[na]a(\.gz)?$/, '.dict'))

    // ── CardiacGeneAtlas panel BED (shared by all downstream steps) ─────────
    // Convert panels list to comma-separated string for the process
    def panels_csv = params.panels.collect { it.toString().toUpperCase() }.join(',')

    MAKE_PANEL_BED(cardioGenesAbs, params.gene_tier, panels_csv, geneBedAbs)
    def core_bed     = MAKE_PANEL_BED.out.core_bed
    def extended_bed = MAKE_PANEL_BED.out.extended_bed
    def all_bed      = MAKE_PANEL_BED.out.all_bed

    // ═══════════════════════════════════════════════════════════════════════
    // PLATFORM: PacBio HiFi
    // ═══════════════════════════════════════════════════════════════════════
    def aligned_ch   = Channel.empty()
    def caller_done  = Channel.empty()

    if (params.platform == 'pacbio') {

        // QC — NanoStat
        if (!params.bam_input_dir) {
            NANOSTAT(samples_ch)
            MULTIQC_QC(
                Channel.empty(),
                NANOSTAT.out.stats.map { it[1] }.collect()
            )
        }

        // Alignment
        if (params.bam_input_dir) {
            aligned_ch = samples_ch.map { sid, f ->
                tuple(sid,
                      file("${params.bam_input_dir}/${sid}.aligned.bam"),
                      file("${params.bam_input_dir}/${sid}.aligned.bam.bai"))
            }
        } else if (params.pacbio_adapter_trim) {
            PACBIO_ADAPTER_TRIM(samples_ch)
            PBMM2_ALIGN_FASTQ(PACBIO_ADAPTER_TRIM.out.fastq, ref)
            aligned_ch = PBMM2_ALIGN_FASTQ.out.bam
        } else {
            PBMM2_ALIGN(samples_ch, ref)
            aligned_ch = PBMM2_ALIGN.out.bam
        }

        // Structural variants — PacBio (Sniffles2 + pbsv)
        if (params.run_sniffles) {
            SNIFFLES2_SAMPLE(aligned_ch, ref)
            SNIFFLES2_COHORT(SNIFFLES2_SAMPLE.out.snrl.map { it[1] }.collect())
            SV_CARDIO_FILTER(SNIFFLES2_COHORT.out.vcf, all_bed)
        }

        if (params.run_pbsv) {
            PBSV_DISCOVER(aligned_ch, ref)
            PBSV_CALL(
                PBSV_DISCOVER.out.svsig.map { it[1] }.collect(),
                ref, ref_fai
            )
        }

        // Optional: full PacBio HiFi-human-WGS-WDL pipeline
        if (params.run_pbwdl) {
            PBWDL_RUN(samples_ch, ref, ref_fai)
            def pbwdl_snvs = PBWDL_RUN.out.snv_vcf
                .filter { sid, vcf -> vcf.exists() && vcf.size() > 0 }
                .map { sid, vcf -> vcf }
                .collect()
            def pbwdl_svs = PBWDL_RUN.out.sv_vcf
                .filter { sid, vcf -> vcf.exists() && vcf.size() > 0 }
                .map { sid, vcf -> vcf }
                .collect()
            PBWDL_MERGE_RESULTS(pbwdl_snvs, pbwdl_svs)
            caller_done = caller_done.mix(
                PBWDL_MERGE_RESULTS.out.done.map { -> 'pbwdl' }
            )
        }

    // ═══════════════════════════════════════════════════════════════════════
    // PLATFORM: Illumina NovaSeq
    // ═══════════════════════════════════════════════════════════════════════
    } else if (params.platform == 'illumina') {

        // Detect paired vs single-end and convert to FASTQ if needed
        INPUT_TO_FASTQ(samples_ch.map { sid, f ->
            def fname = f.name.toLowerCase()
            def fmt = fname.endsWith('.bam') || fname.endsWith('.ubam') ? 'bam' :
                      fname.endsWith('.cram')                           ? 'cram' :
                      fname.endsWith('.fastq.gz') || fname.endsWith('.fq.gz') ? 'fastq_gz' :
                      fname.endsWith('.fastq') || fname.endsWith('.fq')       ? 'fastq' :
                      fname.endsWith('.fasta.gz') || fname.endsWith('.fa.gz') ? 'fasta_gz' :
                      fname.endsWith('.fasta')    || fname.endsWith('.fa')    ? 'fasta' : 'bam'
            tuple(sid, f, fmt)
        })
        def pe_ch = INPUT_TO_FASTQ.out.paired
        def se_ch = INPUT_TO_FASTQ.out.single

        // Adapter trimming with fastp
        FASTP(pe_ch)
        FASTP_SE(se_ch)
        def trimmed_ch = FASTP.out.trimmed.mix(FASTP_SE.out.trimmed)

        // QC
        def fastqc_ch = FASTP.out.trimmed.map { sid, r1, r2 -> tuple(sid, r1) }
                            .mix(FASTP_SE.out.trimmed)
        FASTQC(fastqc_ch)
        MULTIQC_QC(FASTQC.out.zip.collect(), Channel.empty())

        // Alignment — BWA-MEM2
        def bwa_idx = file(params.bwa_idx ?: params.ref)
        BWAMEM2_ALIGN(FASTP.out.trimmed, ref, bwa_idx)
        GATK_MARKDUP_ILLUMINA(BWAMEM2_ALIGN.out.bam)
        def markdup_ch = GATK_MARKDUP_ILLUMINA.out.bam

        // BQSR
        if (params.run_bqsr) {
            GATK_BASERECALIBRATOR(
                markdup_ch, ref, ref_fai, ref_dict,
                file(params.bqsr_dbsnp),
                file(params.bqsr_dbsnp + '.tbi'),
                file(params.bqsr_mills),
                file(params.bqsr_mills + '.tbi'),
                file(params.bqsr_1000g),
                file(params.bqsr_1000g + '.tbi')
            )
            GATK_APPLYBQSR(markdup_ch, GATK_BASERECALIBRATOR.out.recal_table, ref, ref_fai, ref_dict)
            aligned_ch = GATK_APPLYBQSR.out.bam
        } else {
            aligned_ch = markdup_ch
        }

        // Structural variants — Manta
        if (params.run_manta) {
            MANTA_CONFIGURE(aligned_ch, ref, ref_fai)
            MANTA_RUN(MANTA_CONFIGURE.out.rundir)
            def manta_vcfs = MANTA_RUN.out.sv_vcf.map { sid, vcf, tbi -> vcf }.collect()
            def manta_tbis = MANTA_RUN.out.sv_vcf.map { sid, vcf, tbi -> tbi }.collect()
            MANTA_MERGE(manta_vcfs, manta_tbis)
        }

        // CNV analysis — CNVkit
        if (params.run_cnvkit) {
            def bam_ch_cnv = aligned_ch.map { sid, bam, bai -> bam }.collect()
            def bai_ch_cnv = aligned_ch.map { sid, bam, bai -> bai }.collect()
            CNVKIT_COHORT_REF(bam_ch_cnv, bai_ch_cnv, ref, ref_fai)
            CNVKIT_BATCH(aligned_ch, ref, ref_fai, CNVKIT_COHORT_REF.out.flat_ref.first())
            CNVKIT_CARDIO(CNVKIT_BATCH.out.calls, all_bed)
            CNVKIT_COHORT_SUMMARY(CNVKIT_CARDIO.out.tsv.map { it[1] }.collect())
        }

    // ═══════════════════════════════════════════════════════════════════════
    // PLATFORM: Oxford Nanopore Technology (ONT)
    // ═══════════════════════════════════════════════════════════════════════
    } else if (params.platform == 'ont') {

        // QC with NanoStat
        NANOSTAT(samples_ch)
        MULTIQC_QC(
            Channel.empty(),
            NANOSTAT.out.stats.map { it[1] }.collect()
        )

        // Adapter trimming (optional)
        def ont_input_ch = samples_ch
        if (params.ont_adapter_trim) {
            PORECHOP(samples_ch)
            ont_input_ch = PORECHOP.out.reads
        }

        // Alignment with minimap2
        MINIMAP2_ONT(ont_input_ch, ref)
        aligned_ch = MINIMAP2_ONT.out.bam

        // Structural variants with Sniffles2
        if (params.run_sniffles) {
            SNIFFLES2_SAMPLE(aligned_ch, ref)
            SNIFFLES2_COHORT(SNIFFLES2_SAMPLE.out.snrl.map { it[1] }.collect())
            SV_CARDIO_FILTER(SNIFFLES2_COHORT.out.vcf, all_bed)
        }

        // CNV analysis — Spectre
        if (params.run_spectre) {
            SPECTRE_CNV(aligned_ch, ref, ref_fai)
        }
    }

    // ── Coverage (shared — same steps for all platforms) ──────────────────
    MOSDEPTH(aligned_ch)
    FLAGSTAT(aligned_ch)
    IDXSTATS(aligned_ch)
    PANEL_COVERAGE(aligned_ch, all_bed)

    // ═══════════════════════════════════════════════════════════════════════
    // VARIANT CALLING — shared for all platforms
    // ═══════════════════════════════════════════════════════════════════════

    // ── GATK HaplotypeCaller (gVCF → joint genotyping) ─────────────────────
    if (params.run_gatk) {
        GATK_HAPLOTYPECALLER(aligned_ch, ref, ref_fai, ref_dict, all_bed)

        def gvcf_ch = GATK_HAPLOTYPECALLER.out.gvcf
        GATK_COMBINEGVCFS(
            gvcf_ch.map { it[1] }.collect(),
            gvcf_ch.map { it[2] }.collect(),
            ref, ref_fai, ref_dict, all_bed
        )
        GATK_GENOTYPEGVCFS(GATK_COMBINEGVCFS.out.combined, ref, ref_fai, ref_dict, all_bed)
        GATK_FILTER_SNPS(GATK_GENOTYPEGVCFS.out.raw_vcf, ref, ref_fai, ref_dict)
        GATK_FILTER_INDELS(GATK_GENOTYPEGVCFS.out.raw_vcf, ref, ref_fai, ref_dict)
        GATK_MERGE_FILTERED(
            GATK_FILTER_SNPS.out.snps,
            GATK_FILTER_INDELS.out.indels,
            ref, ref_fai, ref_dict
        )

        def gatk_raw = GATK_MERGE_FILTERED.out.vcf.map { vcf, tbi -> tuple('gatk', vcf, tbi) }

        NORMALIZE_GATK(gatk_raw, ref, ref_fai)
        SNPEFF_GATK(NORMALIZE_GATK.out.vcf)

        // Clinical annotation: VEP (full) or ClinVar + gnomAD (lightweight)
        def gatk_ann = SNPEFF_GATK.out.vcf
        def _gnomad_gatk = params.gnomad_exome_vcf ?: params.gnomad_genome_vcf
        if (params.run_vep && params.vep_cache_dir) {
            VEP_GATK(SNPEFF_GATK.out.vcf, ref, ref_fai)
            gatk_ann = VEP_GATK.out.vcf
        } else {
            if (params.clinvar_vcf) {
                CLINVAR_GATK(gatk_ann)
                gatk_ann = CLINVAR_GATK.out.vcf
            }
            if (_gnomad_gatk) {
                GNOMAD_GATK(gatk_ann)
                gatk_ann = GNOMAD_GATK.out.vcf
            }
        }
        def _gatk_has_gnomad = params.run_vep || _gnomad_gatk
        if (params.gnomad_maf_filter > 0 && _gatk_has_gnomad) {
            MAF_GATK(gatk_ann)
            gatk_ann = MAF_GATK.out.vcf
        }

        PASS_GATK(gatk_ann)
        STATS_GATK(PASS_GATK.out.vcf, ref, ref_fai)
        CARDIO_GATK(PASS_GATK.out.vcf, core_bed, extended_bed)
        ACMG_GATK(CARDIO_GATK.out.core_vcf, file(params.cardio_genes))
        TSV_GATK(CARDIO_GATK.out.core_vcf, CARDIO_GATK.out.extended_vcf)
        caller_done = caller_done.mix(TSV_GATK.out.core_tsv.map { c, f -> c })
    }

    // ── bcftools mpileup/call ───────────────────────────────────────────────
    if (params.run_bcftools) {
        BCFTOOLS_CALL(aligned_ch, ref, ref_fai)
        BCFTOOLS_MERGE(
            BCFTOOLS_CALL.out.vcf.map { it[1] }.collect(),
            BCFTOOLS_CALL.out.vcf.map { it[2] }.collect()
        )
        BCFTOOLS_FILTER(BCFTOOLS_MERGE.out.vcf)

        def bcf_raw = BCFTOOLS_FILTER.out.vcf.map { vcf, csi -> tuple('bcftools', vcf, csi) }

        NORMALIZE_BCF(bcf_raw, ref, ref_fai)
        SNPEFF_BCF(NORMALIZE_BCF.out.vcf)

        def bcf_ann = SNPEFF_BCF.out.vcf
        def _gnomad_bcf = params.gnomad_exome_vcf ?: params.gnomad_genome_vcf
        if (params.run_vep && params.vep_cache_dir) {
            VEP_BCF(SNPEFF_BCF.out.vcf, ref, ref_fai)
            bcf_ann = VEP_BCF.out.vcf
        } else {
            if (params.clinvar_vcf) {
                CLINVAR_BCF(bcf_ann)
                bcf_ann = CLINVAR_BCF.out.vcf
            }
            if (_gnomad_bcf) {
                GNOMAD_BCF(bcf_ann)
                bcf_ann = GNOMAD_BCF.out.vcf
            }
        }
        if (params.gnomad_maf_filter > 0 && (params.run_vep || _gnomad_bcf)) {
            MAF_BCF(bcf_ann)
            bcf_ann = MAF_BCF.out.vcf
        }

        PASS_BCF(bcf_ann)
        STATS_BCF(PASS_BCF.out.vcf, ref, ref_fai)
        CARDIO_BCF(PASS_BCF.out.vcf, core_bed, extended_bed)
        ACMG_BCF(CARDIO_BCF.out.core_vcf, file(params.cardio_genes))
        TSV_BCF(CARDIO_BCF.out.core_vcf, CARDIO_BCF.out.extended_vcf)
        caller_done = caller_done.mix(TSV_BCF.out.core_tsv.map { c, f -> c })
    }

    // ── FreeBayes (haplotype-based Bayesian) ───────────────────────────────
    if (params.run_freebayes) {
        def bam_list = aligned_ch.map { sid, bam, bai -> bam }.collect()
        def bai_list = aligned_ch.map { sid, bam, bai -> bai }.collect()

        FREEBAYES_CALL(bam_list, bai_list, ref, ref_fai, all_bed)
        FREEBAYES_FILTER(FREEBAYES_CALL.out.raw_vcf)

        def fb_raw = FREEBAYES_FILTER.out.vcf.map { vcf, csi -> tuple('freebayes', vcf, csi) }

        NORMALIZE_FB(fb_raw, ref, ref_fai)
        SNPEFF_FB(NORMALIZE_FB.out.vcf)

        def fb_ann = SNPEFF_FB.out.vcf
        def _gnomad_fb = params.gnomad_exome_vcf ?: params.gnomad_genome_vcf
        if (params.run_vep && params.vep_cache_dir) {
            VEP_FB(SNPEFF_FB.out.vcf, ref, ref_fai)
            fb_ann = VEP_FB.out.vcf
        } else {
            if (params.clinvar_vcf) {
                CLINVAR_FB(fb_ann)
                fb_ann = CLINVAR_FB.out.vcf
            }
            if (_gnomad_fb) {
                GNOMAD_FB(fb_ann)
                fb_ann = GNOMAD_FB.out.vcf
            }
        }
        if (params.gnomad_maf_filter > 0 && (params.run_vep || _gnomad_fb)) {
            MAF_FB(fb_ann)
            fb_ann = MAF_FB.out.vcf
        }

        PASS_FB(fb_ann)
        STATS_FB(PASS_FB.out.vcf, ref, ref_fai)
        CARDIO_FB(PASS_FB.out.vcf, core_bed, extended_bed)
        ACMG_FB(CARDIO_FB.out.core_vcf, file(params.cardio_genes))
        TSV_FB(CARDIO_FB.out.core_vcf, CARDIO_FB.out.extended_vcf)
        caller_done = caller_done.mix(TSV_FB.out.core_tsv.map { c, f -> c })
    }

    // ── Clair3 (ONT-specific ML caller — only runs for ONT platform) ─────────
    if (params.run_clair3 && params.platform == 'ont') {
        CLAIR3_CALL(aligned_ch, ref, ref_fai)
        CLAIR3_MERGE(
            CLAIR3_CALL.out.vcf.map { it[1] }.collect(),
            CLAIR3_CALL.out.vcf.map { it[2] }.collect()
        )

        def c3_raw = CLAIR3_MERGE.out.vcf.map { vcf, tbi -> tuple('clair3', vcf, tbi) }

        NORMALIZE_C3(c3_raw, ref, ref_fai)
        SNPEFF_C3(NORMALIZE_C3.out.vcf)

        def c3_ann = SNPEFF_C3.out.vcf
        def _gnomad_c3 = params.gnomad_exome_vcf ?: params.gnomad_genome_vcf
        if (params.run_vep && params.vep_cache_dir) {
            VEP_C3(SNPEFF_C3.out.vcf, ref, ref_fai)
            c3_ann = VEP_C3.out.vcf
        } else {
            if (params.clinvar_vcf) {
                CLINVAR_C3(c3_ann)
                c3_ann = CLINVAR_C3.out.vcf
            }
            if (_gnomad_c3) {
                GNOMAD_C3(c3_ann)
                c3_ann = GNOMAD_C3.out.vcf
            }
        }
        if (params.gnomad_maf_filter > 0 && (params.run_vep || _gnomad_c3)) {
            MAF_C3(c3_ann)
            c3_ann = MAF_C3.out.vcf
        }

        PASS_C3(c3_ann)
        STATS_C3(PASS_C3.out.vcf, ref, ref_fai)
        CARDIO_C3(PASS_C3.out.vcf, core_bed, extended_bed)
        ACMG_C3(CARDIO_C3.out.core_vcf, file(params.cardio_genes))
        TSV_C3(CARDIO_C3.out.core_vcf, CARDIO_C3.out.extended_vcf)
        caller_done = caller_done.mix(TSV_C3.out.core_tsv.map { c, f -> c })
    }

    // ── DeepVariant (DL-based caller; Docker required) ─────────────────────
    if (params.run_deepvariant) {
        DEEPVARIANT(aligned_ch, ref, ref_fai, all_bed)

        GLNEXUS_JOINT_CALL(
            DEEPVARIANT.out.gvcf.map { it[1] }.collect(),
            DEEPVARIANT.out.gvcf.map { it[2] }.collect()
        )

        def dv_raw = GLNEXUS_JOINT_CALL.out.vcf.map { vcf, tbi -> tuple('deepvariant', vcf, tbi) }

        NORMALIZE_DV(dv_raw, ref, ref_fai)
        SNPEFF_DV(NORMALIZE_DV.out.vcf)

        def dv_ann = SNPEFF_DV.out.vcf
        def _gnomad_dv = params.gnomad_exome_vcf ?: params.gnomad_genome_vcf
        if (params.run_vep && params.vep_cache_dir) {
            VEP_DV(SNPEFF_DV.out.vcf, ref, ref_fai)
            dv_ann = VEP_DV.out.vcf
        } else {
            if (params.clinvar_vcf) {
                CLINVAR_DV(dv_ann)
                dv_ann = CLINVAR_DV.out.vcf
            }
            if (_gnomad_dv) {
                GNOMAD_DV(dv_ann)
                dv_ann = GNOMAD_DV.out.vcf
            }
        }
        if (params.gnomad_maf_filter > 0 && (params.run_vep || _gnomad_dv)) {
            MAF_DV(dv_ann)
            dv_ann = MAF_DV.out.vcf
        }

        PASS_DV(dv_ann)
        STATS_DV(PASS_DV.out.vcf, ref, ref_fai)
        CARDIO_DV(PASS_DV.out.vcf, core_bed, extended_bed)
        ACMG_DV(CARDIO_DV.out.core_vcf, file(params.cardio_genes))
        TSV_DV(CARDIO_DV.out.core_vcf, CARDIO_DV.out.extended_vcf)
        caller_done = caller_done.mix(TSV_DV.out.core_tsv.map { c, f -> c })
    }

    // ── Final reporting (deterministic — no AI) ────────────────────────────
    GENERATE_R_FIGURES(caller_done.ifEmpty(['ready']).collect(), outdirAbs)
    GENERATE_REPORT(caller_done.ifEmpty(['ready']).collect(), outdirAbs, configPathAbs, cardioGenesAbs)
}
