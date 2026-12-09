/*
 * clair3.nf — Clair3 variant calling for Oxford Nanopore Technology reads
 *
 * Clair3 is the recommended small variant caller for ONT data.
 * It uses a pileup + full-alignment approach with platform-specific
 * machine learning models.
 *
 * Model selection (set clair3_model in config.yml):
 *   R9.4.1 reads:
 *     r941_prom_sup_g5014      → Guppy 5+ SUP, PromethION/GridION R9.4.1
 *     r941_min_sup_g507        → Guppy 5+ SUP, MinION R9.4.1
 *   R10.4.1 reads:
 *     r1041_e82_400bps_sup_v420   → Dorado SUP, R10.4.1 e8.2 400 bps (recommended)
 *     r1041_e82_400bps_hac_v420   → Dorado HAC, R10.4.1 e8.2 400 bps
 *
 * Check models available on your system:
 *   ls ~/.conda/envs/cardio/lib/python3.10/site-packages/clair3/models/
 *
 * Repo: https://github.com/HKU-BAL/Clair3
 */

process CLAIR3_CALL {
    tag "${sample_id}"
    label 'ont'

    publishDir "${params.outdir}/04_variants/clair3/per_sample", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai

    output:
    tuple val(sample_id),
          path("${sample_id}.clair3.vcf.gz"),
          path("${sample_id}.clair3.vcf.gz.tbi"),  emit: vcf
    tuple val(sample_id),
          path("${sample_id}.clair3.g.vcf.gz"),
          path("${sample_id}.clair3.g.vcf.gz.tbi"), emit: gvcf, optional: true
    path "${sample_id}.clair3.log"

    script:
    // Model path — check config.yml for clair3_model parameter
    // Clair3 bundled models are in the conda env; can also point to a downloaded rerio model
    def model = params.clair3_model ?: 'r941_prom_sup_g5014'
    def model_arg = model.startsWith('/') ? model : "\$(dirname \$(which run_clair3.sh))/../lib/python3.*/site-packages/clair3/models/${model}"
    def gvcf_flag = params.clair3_gvcf ? '--gvcf' : ''
    """
    # Expand model path glob if not absolute
    if [[ "${model}" != /* ]]; then
        MODEL_PATH=\$(ls -d "\$(dirname \$(which run_clair3.sh))"/../lib/python*/site-packages/clair3/models/${model} 2>/dev/null | head -1)
        if [[ -z "\${MODEL_PATH}" ]]; then
            # Try clair3 package models directory
            MODEL_PATH=\$(python3 -c "import clair3; import os; print(os.path.join(os.path.dirname(clair3.__file__), 'models', '${model}'))" 2>/dev/null || echo "")
        fi
        if [[ -z "\${MODEL_PATH}" || ! -d "\${MODEL_PATH}" ]]; then
            echo "WARNING: Clair3 model '${model}' not found. Using model name directly." >&2
            MODEL_PATH="${model}"
        fi
    else
        MODEL_PATH="${model}"
    fi

    run_clair3.sh \\
        --bam_fn=${bam} \\
        --ref_fn=${ref} \\
        --model_path="\${MODEL_PATH}" \\
        --threads=${task.cpus} \\
        --platform=ont \\
        --output=${sample_id}_clair3_out \\
        ${gvcf_flag} \\
        --enable_long_indel \\
        --chunk_size=5000000 \\
        2>&1 | tee ${sample_id}.clair3.log

    # Extract outputs
    cp ${sample_id}_clair3_out/merge_output.vcf.gz     ${sample_id}.clair3.vcf.gz
    tabix -p vcf ${sample_id}.clair3.vcf.gz

    if [[ "${params.clair3_gvcf}" == "true" && -f ${sample_id}_clair3_out/merge_output.gvcf.gz ]]; then
        cp ${sample_id}_clair3_out/merge_output.gvcf.gz    ${sample_id}.clair3.g.vcf.gz
        tabix -p vcf ${sample_id}.clair3.g.vcf.gz
    fi
    """
}

// Merge per-sample Clair3 VCFs into a cohort VCF
process CLAIR3_MERGE {
    label 'call'

    publishDir "${params.outdir}/04_variants/clair3", mode: params.publish_mode

    input:
    path vcf_files
    path tbi_files

    output:
    tuple path("cohort.clair3.merged.vcf.gz"),
          path("cohort.clair3.merged.vcf.gz.tbi"), emit: vcf

    script:
    """
    ls *.clair3.vcf.gz 2>/dev/null | sort > vcf_list.txt
    n=\$(wc -l < vcf_list.txt)

    if [[ "\${n}" -eq 0 ]]; then
        echo "ERROR: no Clair3 VCFs found" >&2
        exit 1
    elif [[ "\${n}" -eq 1 ]]; then
        # Single sample — just copy
        cp \$(cat vcf_list.txt) cohort.clair3.merged.vcf.gz
        tabix -p vcf cohort.clair3.merged.vcf.gz
    else
        bcftools merge \\
            --file-list vcf_list.txt \\
            --missing-to-ref \\
            --output-type z \\
            --output cohort.clair3.merged.vcf.gz \\
            --threads ${task.cpus}
        tabix -p vcf cohort.clair3.merged.vcf.gz
    fi
    """
}
