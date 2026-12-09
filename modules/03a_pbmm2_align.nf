/*
 * pbmm2_align.nf — PacBio HiFi alignment using pbmm2
 *
 * Why pbmm2 instead of minimap2 for PacBio data?
 * ─────────────────────────────────────────────────
 * pbmm2 is PacBio's official aligner, wrapping minimap2 with:
 *   - Native PacBio BAM I/O (no BAM→FASTQ conversion needed)
 *   - Automatic BAM tag preservation (kinetics, pulse info for methylation)
 *   - PacBio-validated presets (CCS/HIFI, SUBREAD, etc.)
 *   - Proper read group (RG) tag handling from PacBio BAM headers
 *   - Better handling of PacBio-specific ZMW information
 *
 * Why NOT BWA-MEM2 for HiFi?
 * ─────────────────────────────────────────────────
 * BWA-MEM2 is designed for SHORT reads (Illumina, 100–300 bp).
 * PacBio HiFi reads are 10,000–25,000 bp. BWA-MEM2 cannot efficiently
 * align reads this long and will produce poor mappings.
 */

process PBMM2_ALIGN {
    tag "${sample_id}"
    label 'align'
    conda params.conda_env

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(input_bam)   // native PacBio BAM (.ccs.bam or unaligned HiFi BAM)
    path ref                                 // reference FASTA or pre-built .mmi index

    output:
    tuple val(sample_id), path("${sample_id}.aligned.bam"), path("${sample_id}.aligned.bam.bai"), emit: bam
    path "${sample_id}.pbmm2.log"

    script:
    // Use pre-built .mmi if provided via params.ref_mmi, otherwise use FASTA (pbmm2 auto-indexes)
    def ref_arg = params.ref_mmi ? params.ref_mmi : ref
    """
    pbmm2 align \\
        --num-threads ${task.cpus} \\
        --preset ${params.pbmm2_preset} \\
        --sample ${sample_id} \\
        --sort \\
        --unmapped \\
        --log-level INFO \\
        ${ref_arg} \\
        ${input_bam} \\
        ${sample_id}.aligned.bam \\
        2>${sample_id}.pbmm2.log

    [[ -f "${sample_id}.aligned.bam.bai" ]] || \\
        samtools index -@ ${task.cpus} ${sample_id}.aligned.bam

    samtools flagstat ${sample_id}.aligned.bam >> ${sample_id}.pbmm2.log
    """
}

// Adapter trimming for PacBio HiFi — removes SMRTbell adapters using cutadapt
// Run when params.pacbio_adapter_trim = true (off by default for standard CCS BAMs)
// Converts BAM → FASTQ → adapter-trimmed FASTQ; chimeric reads (adapter in middle) are
// filtered out by minimum-length since they become very short after trimming
process PACBIO_ADAPTER_TRIM {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/01_qc/adapter_trim", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}.trimmed.fastq.gz"), emit: fastq
    path "${sample_id}.cutadapt.log"

    script:
    def min_len = params.pacbio_min_read_length ?: 500
    // PacBio SMRTbell hairpin adapter — both orientations
    def adapter_fwd = "ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT"
    def adapter_rev = "ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT"
    """
    samtools fastq -@ ${task.cpus} -T '*' ${bam} | \\
    cutadapt \\
        -a ${adapter_fwd} \\
        -a ${adapter_rev} \\
        --minimum-length ${min_len} \\
        --cores ${task.cpus} \\
        -o ${sample_id}.trimmed.fastq.gz \\
        - \\
        2>&1 | tee ${sample_id}.cutadapt.log
    """
}

// pbmm2 for FASTQ input — used after adapter trimming or when input is already FASTQ
// pbmm2 accepts FASTQ directly with the same presets as BAM input
process PBMM2_ALIGN_FASTQ {
    tag "${sample_id}"
    label 'align'
    conda params.conda_env

    publishDir "${params.outdir}/02_aligned", mode: params.publish_mode,
        enabled: params.save_bam

    input:
    tuple val(sample_id), path(fastq)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.aligned.bam"), path("${sample_id}.aligned.bam.bai"), emit: bam
    path "${sample_id}.pbmm2.log"

    script:
    def ref_arg = params.ref_mmi ? params.ref_mmi : ref
    """
    pbmm2 align \\
        --num-threads ${task.cpus} \\
        --preset ${params.pbmm2_preset} \\
        --sample ${sample_id} \\
        --sort \\
        --unmapped \\
        --log-level INFO \\
        ${ref_arg} \\
        ${fastq} \\
        ${sample_id}.aligned.bam \\
        2>${sample_id}.pbmm2.log

    [[ -f "${sample_id}.aligned.bam.bai" ]] || \\
        samtools index -@ ${task.cpus} ${sample_id}.aligned.bam

    samtools flagstat ${sample_id}.aligned.bam >> ${sample_id}.pbmm2.log
    """
}

// pbsv discover — signature collection for structural variants (Step 1 of 2)
process PBSV_DISCOVER {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/05_svs/pbsv/svsig", mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.svsig.gz"), emit: svsig

    script:
    """
    pbsv discover \\
        --log-level INFO \\
        --tandem-repeats ${params.tandem_repeats_bed ?: '/dev/null'} \\
        ${bam} \\
        ${sample_id}.svsig.gz \\
        2>&1 | tee ${sample_id}.pbsv_discover.log
    """
}

// pbsv call — joint SV calling (Step 2 of 2)
process PBSV_CALL {
    label 'medium'
    conda params.conda_env

    publishDir "${params.outdir}/05_svs/pbsv", mode: params.publish_mode

    input:
    path svsigs    // all .svsig.gz files
    path ref
    path ref_fai

    output:
    tuple path("cohort.pbsv.vcf.gz"), path("cohort.pbsv.vcf.gz.tbi"), emit: vcf

    script:
    def svsig_args = svsigs.collect { it.toString() }.join(' ')
    """
    # pbsv does not recognise .fna extension — symlink with .fasta so it is accepted
    ln -sf \$(realpath ${ref}) ref_pbsv.fasta

    pbsv call \\
        --log-level INFO \\
        --num-threads ${task.cpus} \\
        --hifi \\
        ref_pbsv.fasta \\
        ${svsig_args} \\
        cohort.pbsv.vcf 2>&1 | tee pbsv_call.log

    bgzip -@ ${task.cpus} cohort.pbsv.vcf
    tabix -p vcf cohort.pbsv.vcf.gz
    """
}
