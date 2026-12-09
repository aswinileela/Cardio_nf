/*
 * Alignment Module — minimap2 (map-hifi preset) → samtools sort/index
 * Designed for PacBio HiFi CCS/SMRT reads
 */

// Align HiFi BAM to GRCh38 using minimap2 map-hifi preset
process MINIMAP2_ALIGN {
    tag "${sample_id}"
    label 'align'

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(input_bam)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai"), emit: bam
    path "${sample_id}.align.log"

    script:
    def rg = "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:PACBIO\\tLB:lib1\\tPU:${sample_id}"
    """
    # Extract reads from PacBio BAM and align with minimap2 map-hifi preset
    samtools fastq -@ 4 -T '*' ${input_bam} 2>/dev/null | \\
        minimap2 -ax ${params.minimap2_preset} \\
            -R '${rg}' \\
            -t ${task.cpus - 4} \\
            --secondary=no \\
            --MD \\
            ${ref} - 2>${sample_id}.align.log | \\
        samtools sort -@ 4 -m ${params.sort_mem} -T ${params.tmp_dir}/${sample_id} \\
            -o ${sample_id}.sorted.bam

    samtools index -@ ${task.cpus} ${sample_id}.sorted.bam
    """
}

// Mark duplicates (optional for HiFi — PCR-free, but good practice for joint calling)
process MARK_DUPLICATES {
    tag "${sample_id}"
    label 'gatk'

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.markdup.bam"), path("${sample_id}.markdup.bam.bai"), emit: bam
    path "${sample_id}.markdup_metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \\
        --java-options '${params.gatk_java_opts}' \\
        -I ${bam} \\
        -O ${sample_id}.markdup.bam \\
        -M ${sample_id}.markdup_metrics.txt \\
        --TMP_DIR ${params.tmp_dir} \\
        --VALIDATION_STRINGENCY LENIENT \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 2>&1 | tee ${sample_id}.markdup.log

    samtools index -@ ${task.cpus} ${sample_id}.markdup.bam
    """
}
