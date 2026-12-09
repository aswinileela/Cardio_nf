/*
 * pbwdl.nf — PacBio HiFi-human-WGS-WDL pipeline integration
 *
 * The official PacBio WGS pipeline (HiFi-human-WGS-WDL) runs as a WDL workflow
 * and includes:
 *   - pbmm2 (alignment)
 *   - DeepVariant (small variant calling, PACBIO mode)
 *   - pbsv (structural variants)
 *   - HiFiCNV (copy number variants)
 *   - TRGT (tandem repeat genotyping)
 *   - HiPhase (phasing)
 *   - Paraphase (difficult gene regions: SMN1/2, CYP2D6, etc.)
 *
 * Runs via miniwdl (local workstation) or Cromwell (HPC/cloud).
 * Results are imported into the Nextflow reporting pipeline.
 *
 * Repo: https://github.com/PacificBiosciences/HiFi-human-WGS-WDL
 */

process PBWDL_RUN {
    tag "${sample_id}"
    label 'high'
    // Label 'high' requests 16 cpus/64GB per task; this machine has 24 cpus.
    // Running >1 concurrently oversubscribes CPU/RAM heavily, which increases
    // system load and appears to raise the odds of hitting a JVM zombie-reaping
    // race under heavy forking (miniwdl forks a process + Docker container per
    // WDL scatter chunk) that aborts the whole Nextflow session. Serializing
    // trades some wall-clock time for reliability.
    maxForks 1
    conda params.conda_env

    // Two separate publishDir rules, scoped by pattern:
    // 1) The two small VCF outputs (the only files PBWDL_MERGE_RESULTS/the report
    //    actually consume) get a real 'copy' — small, safe, no symlink issues.
    // 2) The raw results_dir (miniwdl's full scratch tree, 100-300GB per sample)
    //    gets 'symlink' instead of copying. Originally this used 'copyNoFollow' to
    //    dodge a crash from dangling container-context symlinks inside it (fixed
    //    2026-07-11), but copyNoFollow still DUPLICATES the entire tree on top of
    //    the copy already sitting in nextflow_work — this filled the disk to 100%
    //    and crashed mid-publish for HG00621 on 2026-07-14 ("No space left on
    //    device"). 'symlink' just points at the existing nextflow_work copy —
    //    still browsable from results_test10, zero duplication, and never touches
    //    the dangling symlinks since it doesn't copy file-by-file at all.
    // NOTE: patterns are plain strings (not closures), evaluated at script-parse
    // time, so they must NOT reference task-scoped vars like sample_id — doing so
    // threw MissingPropertyException and crashed every launch on 2026-07-19 before
    // any task even ran. Generic globs work fine since pattern matching is already
    // scoped to this task instance's own declared outputs (no cross-sample risk).
    publishDir { "${params.outdir}/04_variants/pbwdl/${sample_id}" }, mode: 'copy', pattern: "*.pbwdl.*.vcf.gz"
    publishDir { "${params.outdir}/04_variants/pbwdl/${sample_id}" }, mode: 'symlink', pattern: "*_pbwdl"

    input:
    tuple val(sample_id), path(input_bam)
    path ref
    path ref_fai

    output:
    tuple val(sample_id), path("${sample_id}_pbwdl/"), emit: results_dir, optional: true
    tuple val(sample_id), path("${sample_id}.pbwdl.small_variants.vcf.gz"), optional: true, emit: snv_vcf
    tuple val(sample_id), path("${sample_id}.pbwdl.sv.vcf.gz"), optional: true,             emit: sv_vcf

    script:
    def wdl_dir = params.pbwdl_dir ?: "${projectDir}/pbwdl"
    // HiFi-human-WGS-WDL v3+ uses singleton.wdl for single-sample runs
    def wdl_main = "${wdl_dir}/workflows/singleton.wdl"
    """
    set -o pipefail

    # Check WDL pipeline is available
    if [[ ! -f "${wdl_main}" ]]; then
        echo "WARNING: HiFi-human-WGS-WDL not found at ${wdl_main}"
        echo "Run: git clone https://github.com/PacificBiosciences/HiFi-human-WGS-WDL.git ${wdl_dir}"
        exit 0
    fi

    # Check miniwdl
    if ! command -v miniwdl &>/dev/null; then
        echo "WARNING: miniwdl not installed. Install with: conda run -n wdl_env pip install miniwdl"
        exit 0
    fi

    # Resolve ref_map_file — must be a TSV (not a FASTA)
    REF_MAP_FILE="${params.pbwdl_ref_map}"
    if [[ -z "\${REF_MAP_FILE}" || ! -f "\${REF_MAP_FILE}" ]]; then
        echo "WARNING: pbwdl_ref_map not set or not found. pbWDL requires a ref_map TSV with"
        echo "         hifi-wdl-resources (TRGT beds, sawfish files, pharmcat positions, etc.)"
        echo "         Download resources from: https://github.com/PacificBiosciences/HiFi-human-WGS-WDL"
        echo "         Then set pbwdl_ref_map in config.yml to the path of your GRCh38.ref_map.tsv"
        exit 0
    fi

    # Build input JSON — workflow name is humanwgs_singleton (v3+)
    cat > ${sample_id}_inputs.json << JSONEOF
    {
        "humanwgs_singleton.sample_id": "${sample_id}",
        "humanwgs_singleton.sex": "${params.sample_sex ?: 'unknown'}",
        "humanwgs_singleton.hifi_reads": ["${input_bam}"],
        "humanwgs_singleton.ref_map_file": "\${REF_MAP_FILE}",
        "humanwgs_singleton.backend": "HPC",
        "humanwgs_singleton.preemptible": false
    }
    JSONEOF

    # Run pbWDL pipeline — miniwdl resolves WDL imports relative to the WDL file location
    # allow_any_input lets miniwdl access ref index files not explicitly listed in inputs JSON
    export MINIWDL__FILE_IO__ALLOW_ANY_INPUT=true
    TASK_DIR=\$(pwd)
    miniwdl run \\
        ${wdl_main} \\
        --input \${TASK_DIR}/${sample_id}_inputs.json \\
        --dir \${TASK_DIR}/${sample_id}_pbwdl \\
        --verbose \\
        2>&1 | tee \${TASK_DIR}/${sample_id}.pbwdl.log

    # Extract key outputs.
    # NOTE: HiFi-human-WGS-WDL v3+ (humanwgs_singleton workflow) names final outputs
    # phased_small_variant_vcf / phased_sv_vcf, published under out/<output_name>/ —
    # NOT "*.deepvariant.vcf.gz" / "*.pbsv.vcf.gz" as older glob patterns assumed here
    # (those matched nothing; confirmed via outputs.json after HG01891 completed
    # 2026-07-11 that these two target files were silently never created).
    find ${sample_id}_pbwdl -path "*/out/phased_small_variant_vcf/*.vcf.gz" | head -1 | \\
        xargs -I{} cp {} ${sample_id}.pbwdl.small_variants.vcf.gz 2>/dev/null || true
    find ${sample_id}_pbwdl -path "*/out/phased_sv_vcf/*.vcf.gz" | head -1 | \\
        xargs -I{} cp {} ${sample_id}.pbwdl.sv.vcf.gz 2>/dev/null || true

    echo "pbWDL run complete for ${sample_id}"
    """
}

// Collect and merge pbWDL outputs across all samples
process PBWDL_MERGE_RESULTS {
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/04_variants/pbwdl", mode: params.publish_mode

    input:
    path snv_vcfs
    path sv_vcfs

    output:
    tuple path("cohort.pbwdl.merged.vcf.gz"), path("cohort.pbwdl.merged.vcf.gz.csi"), optional: true, emit: snv_vcf
    tuple path("cohort.pbwdl.sv.merged.vcf.gz"), path("cohort.pbwdl.sv.merged.vcf.gz.tbi"), optional: true, emit: sv_vcf
    path "pbwdl_merge_done.txt", emit: done

    script:
    """
    # Index every per-sample VCF first — PBWDL_RUN's extraction step (see pbwdl.nf
    # PBWDL_RUN) copies the raw small_variants/sv VCFs but never creates .tbi/.csi
    # index files, and bcftools merge requires one. Confirmed root cause of
    # PBWDL_MERGE_RESULTS failing with exit 255 ("Could not retrieve index file")
    # on 2026-07-24 after all 9 samples had otherwise completed successfully.
    # Fixed HERE (not in PBWDL_RUN) deliberately: editing PBWDL_RUN's script would
    # change its task hash and force all 9 already-completed samples to redo their
    # full multi-hour computation just to add an index file.
    for f in *.pbwdl.small_variants.vcf.gz *.pbwdl.sv.vcf.gz; do
        [[ -f "\$f" ]] && bcftools index --tbi -f "\$f"
    done

    # Merge small variant VCFs
    ls *.pbwdl.small_variants.vcf.gz 2>/dev/null | sort > snv_list.txt
    if [[ -s snv_list.txt ]]; then
        bcftools merge \\
            --file-list snv_list.txt \\
            --missing-to-ref \\
            --output-type z \\
            --output cohort.pbwdl.merged.vcf.gz
        bcftools index --csi cohort.pbwdl.merged.vcf.gz
    fi

    # Merge SV VCFs
    ls *.pbwdl.sv.vcf.gz 2>/dev/null | sort > sv_list.txt
    if [[ -s sv_list.txt ]]; then
        bcftools merge \\
            --file-list sv_list.txt \\
            --output-type z \\
            --output cohort.pbwdl.sv.merged.vcf.gz 2>/dev/null || \\
        SURVIVOR merge sv_list.txt 1000 1 1 1 0 50 cohort.pbwdl.sv.survivor.vcf && \\
            bgzip cohort.pbwdl.sv.survivor.vcf && \\
            mv cohort.pbwdl.sv.survivor.vcf.gz cohort.pbwdl.sv.merged.vcf.gz
        tabix -p vcf cohort.pbwdl.sv.merged.vcf.gz 2>/dev/null || true
    fi

    echo "pbWDL merge complete" > pbwdl_merge_done.txt
    """
}
