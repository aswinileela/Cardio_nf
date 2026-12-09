/*
 * deepvariant.nf — Google DeepVariant variant calling
 * Best-in-class accuracy for PacBio HiFi and Illumina WGS
 *
 * Modes:
 *   PACBIO       → PacBio HiFi CCS reads (Sequel II / Revio)
 *   WGS          → Illumina whole-genome sequencing
 *   WES          → Illumina whole-exome sequencing
 *   ONT_R104     → ONT R10.4+ Q20 reads (Dorado SUP)
 *   ONT          → ONT R9.4.1 reads (legacy Guppy)
 *
 * Runs via Docker image google/deepvariant (official release, ships the
 * run_deepvariant wrapper + bundled models).
 *
 * NOTE (2026-07-29): originally tried via conda env 'deepvariant' (bioconda
 * deepvariant=1.10.0) per the comment this used to have, but that package
 * only installs the low-level dv_make_examples.py / dv_call_variants.py /
 * dv_postprocess_variants.py stage scripts — NOT the run_deepvariant wrapper
 * this module calls — and ships no model checkpoints (share/.../models never
 * populated). Confirmed via `conda run -n deepvariant which run_deepvariant`
 * (not found) and the package's file manifest. All 9 samples failed
 * immediately with "run_deepvariant: command not found" the first time
 * run_freebayes+run_deepvariant were enabled together. Switched to the
 * Docker image (google/deepvariant:1.10.0, matching the intended conda
 * version, already present locally) instead of trying to hand-build the
 * 3-stage pipeline or download models separately.
 */

process DEEPVARIANT {
    tag "${sample_id}"
    label 'high'
    container "google/deepvariant:${params.deepvariant_version ?: '1.10.0'}"

    publishDir "${params.outdir}/04_variants/deepvariant/per_sample", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai
    path panel_bed

    output:
    tuple val(sample_id), path("${sample_id}.deepvariant.vcf.gz"), path("${sample_id}.deepvariant.vcf.gz.tbi"), emit: vcf
    tuple val(sample_id), path("${sample_id}.deepvariant.g.vcf.gz"), path("${sample_id}.deepvariant.g.vcf.gz.tbi"), emit: gvcf, optional: true

    script:
    def dv_model = params.platform == 'pacbio'
        ? 'PACBIO'
        : (params.platform == 'ont'
            ? (params.ont_preset == 'lr:hq' ? 'ONT_R104' : 'ONT')
            : 'WGS')
    // Restrict to the cardiomyopathy panel, same as GATK/FreeBayes (panel_bed, from
    // MAKE_PANEL_BED). Confirmed 2026-08-01: unrestricted whole-genome DeepVariant took
    // 4+ hours per sample with only 2 of 9 samples running concurrently (label 'high' =
    // 16cpu/64GB each vs. this machine's 32-cpu/180GB budget) — would have taken a day
    // or more to finish all 9. Panel-restricted (--regions), verified standalone: ~13 min
    // for one sample, 10,325 variants. Whole-genome discovery is already covered by
    // bcftools; this report only needs the cardio panel.
    // NOTE 2026-09-10: this restriction was silently unwired in the cardio_full merge —
    // gated on `params.gatk_intervals`, a config key nothing ever set, so DeepVariant
    // (and GATK/FreeBayes, same bug) had been running genome-wide the whole time.
    // Confirmed via a live make_examples process with no --regions flag at all. Fixed by
    // taking the panel BED as a real process input instead of an unpopulated param.
    def regions_arg = "--regions=${panel_bed}"
    """
    /opt/deepvariant/bin/run_deepvariant \\
        --model_type=${dv_model} \\
        --ref=${ref} \\
        --reads=${bam} \\
        ${regions_arg} \\
        --output_vcf=${sample_id}.deepvariant.vcf.gz \\
        --output_gvcf=${sample_id}.deepvariant.g.vcf.gz \\
        --num_shards=${task.cpus} \\
        --sample_name=${sample_id} \\
        2>&1 | tee ${sample_id}.deepvariant.log
    test \${PIPESTATUS[0]} -eq 0

    [[ -f "${sample_id}.deepvariant.vcf.gz.tbi" ]] || \\
        tabix -p vcf ${sample_id}.deepvariant.vcf.gz
    [[ -f "${sample_id}.deepvariant.g.vcf.gz.tbi" ]] || \\
        tabix -p vcf ${sample_id}.deepvariant.g.vcf.gz 2>/dev/null || true
    """
}

// GLnexus — joint genotyping of DeepVariant per-sample gVCFs
process GLNEXUS_JOINT_CALL {
    label 'high'
    conda params.deepvariant_env

    publishDir "${params.outdir}/04_variants/deepvariant", mode: params.publish_mode

    input:
    path gvcfs
    path tbis

    output:
    tuple path("cohort.deepvariant.joint.vcf.gz"), path("cohort.deepvariant.joint.vcf.gz.tbi"), emit: vcf

    script:
    def glnexus_config = params.platform == 'illumina' ? 'DeepVariant' : 'DeepVariant_unfiltered'
    """
    ls *.deepvariant.g.vcf.gz | sort > gvcf_list.txt

    # bcftools' long --output flag is ambiguous in this installed version (matches
    # both --output-type and --output-file) — confirmed 2026-08-02, use unambiguous
    # -o instead. Also check PIPESTATUS[1] (bcftools, the last/failing command),
    # not PIPESTATUS[0] (glnexus_cli) — the original check would have missed this
    # exact failure since glnexus_cli itself succeeded upstream of the pipe.
    glnexus_cli \\
        --config ${glnexus_config} \\
        --list gvcf_list.txt \\
        2>glnexus.log | \\
    bcftools view --output-type v -o cohort.deepvariant.glnexus.vcf
    test \${PIPESTATUS[1]} -eq 0

    # The DeepVariant_unfiltered GLnexus config deliberately applies no hard
    # filtering, leaving FILTER unset (".") rather than writing "PASS" — GLnexus's
    # own convention for "not evaluated/nothing failed", not a defect. But the
    # shared downstream FILTER_PASS process (modules/annotate.nf, used by every
    # caller) does `bcftools view --apply-filters PASS`, which bcftools does NOT
    # treat "." as equivalent to "PASS" — it only accepts the literal string.
    # Confirmed 2026-08-02: this silently dropped all ~19,205 DeepVariant variants
    # (0 survived), while genuinely-flagged "MONOALLELIC" sites (56, a real GLnexus
    # joint-genotyping caveat) correctly should NOT pass. Rewrite "." → "PASS" only
    # (leave MONOALLELIC alone) so DeepVariant's FILTER semantics match every other
    # caller's before the shared PASS step runs.
    awk 'BEGIN{OFS="\\t"} /^#/{print; next} \$7=="."{\$7="PASS"} {print}' \\
        cohort.deepvariant.glnexus.vcf | bgzip > cohort.deepvariant.joint.vcf.gz

    tabix -p vcf cohort.deepvariant.joint.vcf.gz
    """
}
