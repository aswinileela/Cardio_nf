/*
 * cnv.nf — Copy Number Variant (CNV) detection
 *
 * CNVKIT_BATCH        — CNVkit germline WGS CNV calling (Illumina)
 * CNVKIT_COHORT_REF   — Build CNVkit cohort reference from all samples (run once)
 * CNVKIT_CARDIO       — Filter CNV calls to cardiomyopathy genes
 * SPECTRE_CNV         — Spectre long-read CNV calling (ONT)
 *
 * CNVkit notes:
 *   - For germline WGS without a PoN: uses --method wgs (flat reference)
 *   - Provide cnvkit_normal_dir (directory of matched-normal BAMs) for a proper PoN
 *   - Typical CNV resolution: ~50–200 kb for WGS, ~1–5 kb for exome
 *   - Large deletions (e.g., MYBPC3 exon del, PKP2 whole-gene del) are well detected
 *
 * Spectre notes:
 *   - Designed for long-read (ONT ≥15× coverage)
 *   - Detects deletions and duplications ≥50 kb reliably
 *   - Requires mosdepth per-base or windowed coverage as input
 */

// ── Build CNVkit cohort reference (Illumina, run once per cohort) ─────────────
// Run this first if no matched normals are available. Uses all BAMs as mutual reference.
process CNVKIT_COHORT_REF {
    label 'high'
    conda params.conda_env

    publishDir "${params.outdir}/06_cnv/cnvkit_ref", mode: params.publish_mode

    input:
    path bams    // collected list of BAM files (all staged into work dir)
    path bais    // collected list of BAI files (staged alongside BAMs)
    path ref
    path ref_fai

    output:
    path "cohort_flat.cnn", emit: flat_ref
    path "cohort_antitarget.bed", optional: true

    script:
    """
    # Build a flat WGS accessible regions BED (no target regions needed for WGS)
    cnvkit.py access \\
        ${ref} \\
        --output accessible.bed \\
        --min-gap-size 5000

    # Create cohort reference from all staged BAMs (*.bam glob finds them all)
    cnvkit.py reference \\
        *.bam \\
        --fasta ${ref} \\
        --access accessible.bed \\
        --output cohort_flat.cnn \\
        --no-edge \\
        --processes ${task.cpus} 2>&1 | tee cnvkit_ref.log || \\
    cnvkit.py reference \\
        --fasta ${ref} \\
        --access accessible.bed \\
        --output cohort_flat.cnn \\
        --processes ${task.cpus}
    """
}


// ── Per-sample CNVkit calling ─────────────────────────────────────────────────
process CNVKIT_BATCH {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir { "${params.outdir}/06_cnv/cnvkit/${sample_id}" }, mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai
    path flat_ref    // cohort reference CNN (optional — use file('NO_FILE') if absent)

    output:
    tuple val(sample_id), path("${sample_id}.call.cns"), emit: calls
    tuple val(sample_id), path("${sample_id}.cnr"),      emit: ratios
    path "${sample_id}.scatter.png", optional: true
    path "${sample_id}.diagram.pdf", optional: true

    script:
    def has_ref = flat_ref.name != 'NO_FILE'
    def ref_arg = has_ref ? "--reference ${flat_ref}" : "--method wgs --no-edge"
    """
    # CNVkit batch: WGS germline CNV calling
    cnvkit.py batch \\
        ${bam} \\
        ${ref_arg} \\
        --fasta ${ref} \\
        --output-dir . \\
        --processes ${task.cpus} 2>&1 | tee cnvkit_batch.log

    # Locate outputs (cnvkit names by BAM basename)
    BAM_BASE=\$(basename ${bam} .bam)
    [ -f "\${BAM_BASE}.cns" ] && mv "\${BAM_BASE}.cns" "${sample_id}.cns" || true
    [ -f "\${BAM_BASE}.cnr" ] && mv "\${BAM_BASE}.cnr" "${sample_id}.cnr" || true

    # Call copy number segments (germline thresholds)
    cnvkit.py call \\
        ${sample_id}.cns \\
        --method threshold \\
        --thresholds -1.1,-0.4,0.3,0.7 \\
        --output ${sample_id}.call.cns 2>/dev/null || cp ${sample_id}.cns ${sample_id}.call.cns

    # Generate scatter plot and diagram
    cnvkit.py scatter ${sample_id}.cnr \\
        -s ${sample_id}.call.cns \\
        -o ${sample_id}.scatter.png 2>/dev/null || true

    cnvkit.py diagram \\
        -s ${sample_id}.call.cns \\
        -o ${sample_id}.diagram.pdf 2>/dev/null || true
    """
}


// ── Filter CNVkit calls to cardiomyopathy gene panel ─────────────────────────
process CNVKIT_CARDIO {
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/06_cnv/cardio", mode: params.publish_mode

    input:
    tuple val(sample_id), path(calls)
    path cardio_bed

    output:
    tuple val(sample_id), path("${sample_id}.cardio_cnv.tsv"), emit: tsv

    script:
    """
    python3 << 'PYEOF'
import csv, sys
from pathlib import Path

sample_id = "${sample_id}"
calls_file = "${calls}"
bed_file   = "${cardio_bed}"
out_file   = "${sample_id}.cardio_cnv.tsv"

# Load cardiomyopathy BED (chrom, start, end, gene|disease|panel)
cardio_regions = []
with open(bed_file) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith('#') or line.startswith('track'):
            continue
        parts = line.split('\\t')
        if len(parts) >= 3:
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            name = parts[3] if len(parts) > 3 else ''
            gene = name.split('|')[0] if name else chrom
            cardio_regions.append((chrom, start, end, gene))

def overlaps(c1, s1, e1, c2, s2, e2):
    return c1 == c2 and s1 < e2 and e1 > s2

cardio_cnvs = []
try:
    with open(calls_file) as f:
        reader = csv.DictReader(f, delimiter='\\t')
        for row in reader:
            chrom = row.get('chromosome', row.get('chr', ''))
            try:
                start = int(float(row.get('start', 0)))
                end   = int(float(row.get('end', 0)))
                cn    = float(row.get('cn', row.get('copy_number', 2)) or 2)
                log2  = float(row.get('log2', 0) or 0)
            except (ValueError, TypeError):
                continue

            genes_hit = list(set(
                g for c, s, e, g in cardio_regions
                if overlaps(chrom, start, end, c, s, e)
            ))
            if not genes_hit:
                continue

            if cn < 1.5:
                cnv_type = 'Deletion'
            elif cn > 2.5:
                cnv_type = 'Duplication'
            else:
                continue  # skip neutral segments

            size_kb = round((end - start) / 1000, 1)
            cardio_cnvs.append({
                'sample':       sample_id,
                'gene':         ','.join(sorted(genes_hit)),
                'chrom':        chrom,
                'start':        start,
                'end':          end,
                'size_kb':      size_kb,
                'copy_number':  round(cn, 2),
                'log2_ratio':   round(log2, 3),
                'cnv_type':     cnv_type,
            })
except Exception as e:
    print(f"Warning: {e}", file=sys.stderr)

with open(out_file, 'w', newline='') as f:
    if cardio_cnvs:
        writer = csv.DictWriter(f, fieldnames=list(cardio_cnvs[0].keys()), delimiter='\\t')
        writer.writeheader()
        writer.writerows(cardio_cnvs)
    else:
        f.write('# No CNV events in cardiomyopathy gene panel\\n')

n = len(cardio_cnvs)
dels = sum(1 for c in cardio_cnvs if c['cnv_type'] == 'Deletion')
dups = sum(1 for c in cardio_cnvs if c['cnv_type'] == 'Duplication')
print(f"CNV cardio filter [{sample_id}]: {n} events ({dels} del, {dups} dup)")
PYEOF
    """
}


// ── Cohort-level CNV summary (merge per-sample cardio CNV TSVs) ───────────────
process CNVKIT_COHORT_SUMMARY {
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/06_cnv", mode: params.publish_mode

    input:
    path tsv_list    // collected list of *.cardio_cnv.tsv files

    output:
    path "cohort.cardio_cnv.tsv",  emit: tsv
    path "cohort.cardio_cnv.json", emit: json

    script:
    """
    python3 << 'PYEOF'
import csv, json, glob, sys
from pathlib import Path
from collections import defaultdict

tsv_files = glob.glob('*.cardio_cnv.tsv')
all_cnvs = []

for tsv in tsv_files:
    with open(tsv) as f:
        lines = f.readlines()
    if not lines or lines[0].startswith('#'):
        continue
    try:
        reader = csv.DictReader(open(tsv), delimiter='\\t')
        for row in reader:
            all_cnvs.append(dict(row))
    except Exception as e:
        print(f"Warning parsing {tsv}: {e}", file=sys.stderr)

# Write merged TSV
with open('cohort.cardio_cnv.tsv', 'w', newline='') as f:
    if all_cnvs:
        writer = csv.DictWriter(f, fieldnames=list(all_cnvs[0].keys()), delimiter='\\t')
        writer.writeheader()
        writer.writerows(all_cnvs)
    else:
        f.write('# No CNVs detected in cardiomyopathy gene panel\\n')

# Build summary by gene
by_gene = defaultdict(lambda: {'samples': [], 'deletions': 0, 'duplications': 0})
for c in all_cnvs:
    for g in c.get('gene', '').split(','):
        g = g.strip()
        if g:
            by_gene[g]['samples'].append(c.get('sample', ''))
            if c.get('cnv_type') == 'Deletion':
                by_gene[g]['deletions'] += 1
            else:
                by_gene[g]['duplications'] += 1

summary = {
    'total_cnv_events': len(all_cnvs),
    'n_samples_with_cnv': len(set(c.get('sample','') for c in all_cnvs)),
    'by_gene': {g: v for g, v in sorted(by_gene.items(), key=lambda x: len(x[1]['samples']), reverse=True)},
    'all_events': all_cnvs,
}
with open('cohort.cardio_cnv.json', 'w') as f:
    json.dump(summary, f, indent=2, default=str)

print(f"CNV cohort summary: {len(all_cnvs)} events across {summary['n_samples_with_cnv']} samples")
PYEOF
    """
}


// ── Spectre — ONT long-read CNV calling ──────────────────────────────────────
// Spectre v0.2+: https://github.com/fritzsedlazeck/Spectre
// install: conda install -c bioconda spectre
process SPECTRE_CNV {
    tag "${sample_id}"
    label 'medium'
    conda params.conda_env

    publishDir { "${params.outdir}/06_cnv/spectre/${sample_id}" }, mode: params.publish_mode

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref
    path ref_fai

    output:
    tuple val(sample_id), path("${sample_id}.spectre.vcf"), optional: true, emit: vcf
    tuple val(sample_id), path("${sample_id}.spectre_cnv.tsv"), emit: tsv

    script:
    """
    # Run mosdepth in window mode (Spectre needs windowed coverage, 1000 bp windows)
    mosdepth \\
        --threads ${task.cpus} \\
        --quantize 0:5:10:30:100 \\
        --by 1000 \\
        ${sample_id} ${bam}

    COVERAGE_BED="${sample_id}.regions.bed.gz"

    if ! [ -f "\$COVERAGE_BED" ]; then
        echo "Mosdepth regions BED not found; skipping Spectre" >&2
        touch "${sample_id}.spectre.vcf"
        echo -e "sample\\tgene\\tchrom\\tstart\\tend\\tsize_kb\\tcnv_type" > "${sample_id}.spectre_cnv.tsv"
        exit 0
    fi

    if command -v spectre &>/dev/null; then
        spectre CNVCaller \\
            --coverage "\$COVERAGE_BED" \\
            --sample-id ${sample_id} \\
            --output-dir spectre_out \\
            --reference ${ref} \\
            --min-cnv-len 50000 \\
            --threads ${task.cpus} 2>&1 | tee spectre.log

        # Collect outputs
        find spectre_out -name "*.vcf" -exec cp {} "${sample_id}.spectre.vcf" \\; 2>/dev/null || touch "${sample_id}.spectre.vcf"
        find spectre_out -name "*.tsv" -exec cp {} "${sample_id}.spectre_cnv.tsv" \\; 2>/dev/null || \
            echo -e "sample\\tgene\\tchrom\\tstart\\tend\\tsize_kb\\tcnv_type" > "${sample_id}.spectre_cnv.tsv"
    else
        echo "Spectre not installed; skipping ONT CNV (install: conda install -c bioconda spectre)" >&2
        touch "${sample_id}.spectre.vcf"
        echo -e "sample\\tgene\\tchrom\\tstart\\tend\\tsize_kb\\tcnv_type" > "${sample_id}.spectre_cnv.tsv"
    fi
    """
}
