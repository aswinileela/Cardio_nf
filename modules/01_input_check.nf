/*
 * input_check.nf — Detect input format and convert to analysis-ready FASTQ
 * Handles: .bam/.ubam, .fastq/.fastq.gz, .fasta/.fasta.gz, .cram
 *
 * NOTE: pbmm2 can consume BAM directly (preferred for PacBio BAM)
 *       BWA-MEM2 requires FASTQ input
 */

// Detect format from file extension
def detectFormat(filepath) {
    def name = filepath.name.toLowerCase()
    if      (name.endsWith('.bam') || name.endsWith('.ubam'))   return 'bam'
    else if (name.endsWith('.cram'))                             return 'cram'
    else if (name.endsWith('.fastq.gz') || name.endsWith('.fq.gz'))  return 'fastq_gz'
    else if (name.endsWith('.fastq') || name.endsWith('.fq'))   return 'fastq'
    else if (name.endsWith('.fasta.gz') || name.endsWith('.fa.gz'))  return 'fasta_gz'
    else if (name.endsWith('.fasta') || name.endsWith('.fa'))   return 'fasta'
    else return 'unknown'
}

// Convert any input format to FASTQ.gz (used by BWA-MEM2 and as fallback)
process INPUT_TO_FASTQ {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    input:
    tuple val(sample_id), path(input_file), val(format)

    output:
    tuple val(sample_id), path("${sample_id}.r1.fastq.gz"), path("${sample_id}.r2.fastq.gz"), emit: paired, optional: true
    tuple val(sample_id), path("${sample_id}.fastq.gz"),                                       emit: single

    script:
    """
    case "${format}" in
        bam|ubam)
            # Check if paired (Illumina) or single-end (PacBio)
            N_PAIRED=\$(samtools view -c -f 1 ${input_file} 2>/dev/null || echo 0)
            if [[ "\${N_PAIRED}" -gt 0 ]]; then
                # Illumina paired-end BAM
                samtools sort -n -@ ${task.cpus} ${input_file} -o name_sorted.bam
                samtools fastq -@ ${task.cpus} \\
                    -1 ${sample_id}.r1.fastq.gz \\
                    -2 ${sample_id}.r2.fastq.gz \\
                    -0 /dev/null -s /dev/null \\
                    -n name_sorted.bam
                # Also create merged for single-end callers
                cat <(zcat ${sample_id}.r1.fastq.gz) <(zcat ${sample_id}.r2.fastq.gz) | \\
                    gzip -c > ${sample_id}.fastq.gz
            else
                # PacBio single-end BAM (preserves kinetics tags with -T)
                samtools fastq -@ ${task.cpus} -T '*' ${input_file} | \\
                    gzip -c > ${sample_id}.fastq.gz
                cp ${sample_id}.fastq.gz ${sample_id}.r1.fastq.gz
                cp ${sample_id}.fastq.gz ${sample_id}.r2.fastq.gz
            fi
            ;;
        fastq_gz)
            ln -sf ${input_file} ${sample_id}.fastq.gz
            cp ${sample_id}.fastq.gz ${sample_id}.r1.fastq.gz
            cp ${sample_id}.fastq.gz ${sample_id}.r2.fastq.gz
            ;;
        fastq)
            gzip -c ${input_file} > ${sample_id}.fastq.gz
            cp ${sample_id}.fastq.gz ${sample_id}.r1.fastq.gz
            ;;
        fasta|fasta_gz)
            # Convert FASTA to FASTQ with dummy quality scores (Q40)
            if [[ "${format}" == "fasta_gz" ]]; then
                zcat ${input_file} > tmp.fa
            else
                cp ${input_file} tmp.fa
            fi
            awk '/^>/{header=\$0; next} {
                print header; print \$0;
                printf "+\\n";
                n=length(\$0); for(i=1;i<=n;i++) printf "I"; printf "\\n"
            }' tmp.fa | gzip -c > ${sample_id}.fastq.gz
            cp ${sample_id}.fastq.gz ${sample_id}.r1.fastq.gz
            rm -f tmp.fa
            ;;
        cram)
            samtools fastq -@ ${task.cpus} -T '*' ${input_file} | \\
                gzip -c > ${sample_id}.fastq.gz
            cp ${sample_id}.fastq.gz ${sample_id}.r1.fastq.gz
            ;;
        *)
            echo "ERROR: Unknown input format: ${format}" >&2
            exit 1
            ;;
    esac
    """
}

// Validate input BAM (check header, read groups, etc.)
process VALIDATE_BAM {
    tag "${sample_id}"
    label 'low'
    conda params.conda_env

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path(bam), env('IS_ALIGNED'), env('IS_PAIRED'), emit: validated

    script:
    """
    # Check if BAM is aligned
    N_MAPPED=\$(samtools view -c -F 4 ${bam} 2>/dev/null || echo 0)
    N_TOTAL=\$(samtools view -c ${bam} 2>/dev/null || echo 0)

    if [[ "\${N_MAPPED}" -gt 0 && "\${N_TOTAL}" -gt 0 ]]; then
        IS_ALIGNED="true"
    else
        IS_ALIGNED="false"
    fi

    # Check if paired
    N_PAIRED=\$(samtools view -c -f 1 ${bam} 2>/dev/null || echo 0)
    if [[ "\${N_PAIRED}" -gt 0 ]]; then
        IS_PAIRED="true"
    else
        IS_PAIRED="false"
    fi

    echo "Sample: ${sample_id}"
    echo "  Total reads: \${N_TOTAL}"
    echo "  Mapped reads: \${N_MAPPED}"
    echo "  Is aligned: \${IS_ALIGNED}"
    echo "  Is paired: \${IS_PAIRED}"
    """
}
