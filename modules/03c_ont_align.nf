/*
 * ont_align.nf — Oxford Nanopore Technology alignment + adapter trimming
 *
 * Aligner: minimap2 (map-ont or lr:hq preset)
 *   map-ont  → R9.4.1 / R10.4 legacy reads (Guppy basecalling)
 *   lr:hq    → R10.4.1 Q20+ HQ reads (Dorado SUP/HAC basecalling, duplex)
 *              Use lr:hq when median Q ≥ 20 from Dorado Super-Accuracy model
 *
 * Adapter trimming (optional — set ont_adapter_trim: true in config):
 *   porechop_abi — detects and removes ONT adapters from Guppy-basecalled reads
 *   Skip for Dorado-basecalled reads: Dorado removes adapters during basecalling
 *
 * Note: ONT libraries are typically amplification-free (no PCR).
 *       Duplicate marking is NOT recommended for ONT data.
 *       BQSR is NOT applied to ONT (no systematic PCR bias to correct).
 *
 * Outputs: coordinate-sorted BAM + index
 */

// Adapter trimming for ONT reads — use porechop_abi for Guppy-basecalled reads
// Skip for Dorado-basecalled reads (adapters removed during basecalling in Dorado ≥ 0.5)
// Set ont_adapter_trim: true in config.yml to enable
process PORECHOP {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/adapter_trim", mode: params.publish_mode

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}.trimmed.fastq.gz"), emit: reads
    path "${sample_id}.porechop.log"

    script:
    """
    if command -v porechop_abi &>/dev/null; then
        porechop_abi \\
            --input ${reads} \\
            --output ${sample_id}.trimmed.fastq.gz \\
            --threads ${task.cpus} \\
            2>&1 | tee ${sample_id}.porechop.log
    else
        porechop \\
            --input ${reads} \\
            --output ${sample_id}.trimmed.fastq.gz \\
            --threads ${task.cpus} \\
            2>&1 | tee ${sample_id}.porechop.log
    fi
    """
}

process MINIMAP2_ONT {
    tag "${sample_id}"
    label 'ont'

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode, enabled: params.save_bam

    input:
    tuple val(sample_id), path(reads)
    path ref

    output:
    tuple val(sample_id),
          path("${sample_id}.ont.sorted.bam"),
          path("${sample_id}.ont.sorted.bam.bai"), emit: bam

    script:
    // Preset: map-ont for R9.4.1 and most R10.x; lr:hq for R10.4.1 Q20+ Dorado SUP
    def preset = params.ont_preset ?: 'map-ont'
    def rg     = "@RG\\tID:${sample_id}\\tSM:${sample_id}\\tPL:ONT\\tLB:lib1"
    """
    minimap2 \
        -ax ${preset} \
        -R '${rg}' \
        -t ${task.cpus} \
        --secondary=no \
        --MD \
        -Y \
        ${ref} \
        ${reads} \
    | samtools sort \
        -@ ${task.cpus} \
        -m ${params.sort_mem} \
        -o ${sample_id}.ont.sorted.bam

    samtools index -@ ${task.cpus} ${sample_id}.ont.sorted.bam
    """
}
