/*
 * bwamem2_align.nf — Illumina short-read alignment using BWA-MEM2
 *
 * Why BWA-MEM2 for Illumina (NOT for PacBio)?
 * ────────────────────────────────────────────
 * BWA-MEM2 is the state-of-the-art short-read aligner (successor to BWA-MEM).
 * It is 3-4× faster than BWA-MEM with identical results.
 * Designed for reads 70–1000 bp (Illumina NovaSeq: typically 150 bp PE).
 * GATK Best Practices specify BWA-MEM for Illumina variant calling.
 *
 * For PacBio HiFi (10–25 kb reads): use pbmm2 or minimap2 (map-hifi preset).
 * Using BWA-MEM2 on HiFi reads will produce incorrect or missing alignments.
 */

// Primary Illumina aligner: BWA-MEM2
process BWAMEM2_ALIGN {
    tag "${sample_id}"
    label 'align'
    conda params.conda_env

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(r1), path(r2)
    path ref
    path(bwa_idx)   // directory or wildcard of BWA-MEM2 index files

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai"), emit: bam
    path "${sample_id}.bwamem2.log"

    script:
    def rg = "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:ILLUMINA\\tLB:lib1\\tPU:${sample_id}"
    """
    bwa-mem2 mem \\
        -t ${task.cpus} \\
        -R '${rg}' \\
        -M \\
        ${ref} \\
        ${r1} ${r2} \\
        2>${sample_id}.bwamem2.log | \\
    samtools sort -@ 4 -m ${params.sort_mem} -T ${params.tmp_dir}/${sample_id} \\
        -o ${sample_id}.sorted.bam

    samtools index -@ ${task.cpus} ${sample_id}.sorted.bam

    # Append alignment stats to log
    samtools flagstat ${sample_id}.sorted.bam >> ${sample_id}.bwamem2.log
    """
}

// GATK MarkDuplicates — required for Illumina (PCR amplification creates duplicates)
process GATK_MARKDUP_ILLUMINA {
    tag "${sample_id}"
    label 'gatk'

    publishDir "${params.outdir}/02_aligned/markdup", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.markdup.bam"), path("${sample_id}.markdup.bam.bai"), emit: bam
    path "${sample_id}.dup_metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \\
        --java-options '${params.gatk_java_opts}' \\
        -I ${bam} \\
        -O ${sample_id}.markdup.bam \\
        -M ${sample_id}.dup_metrics.txt \\
        --TMP_DIR ${params.tmp_dir} \\
        --VALIDATION_STRINGENCY LENIENT \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \\
        --CREATE_INDEX true \\
        2>&1 | tee ${sample_id}.markdup.log
    """
}

// Build BWA-MEM2 index (run once, not per sample)
process BWAMEM2_INDEX {
    label 'high'
    conda params.conda_env

    publishDir "${params.ref.replaceAll('/[^/]+$','')}", mode: params.publish_mode

    input:
    path ref

    output:
    path "${ref}.*", emit: index

    script:
    """
    bwa-mem2 index ${ref} 2>&1 | tee bwamem2_index.log
    """
}
