/*
 * CardiacGeneAtlas Gene Panel Module
 * ───────────────────────────────────
 * Filters variants to CardiacGeneAtlas gene panels with configurable
 * evidence tiers (1, 1-2, 1-3) and disease panels (A, B, C).
 *
 * Gene data source: CardiacGeneAtlas pipeline_package
 *   - 1,162 genes across 3 disease panels and 4 evidence tiers
 *   - Pre-built GRCh38 BED files (MANE Select / Ensembl canonical transcripts)
 */

// Generate tier- and panel-filtered BED files from CardiacGeneAtlas
process MAKE_PANEL_BED {
    label 'low'
    conda params.conda_env

    publishDir "${params.outdir}/04_variants/panel_bed", mode: params.publish_mode

    input:
    val cardio_genes_path
    val gene_tier
    val panels_csv       // comma-separated: "A,B,C"
    val gene_bed_path

    output:
    path "cardio_panel_core.bed",     emit: core_bed
    path "cardio_panel_extended.bed", emit: extended_bed
    path "cardio_panel_all.bed",      emit: all_bed
    path "panel_summary.tsv",         emit: summary

    script:
    """
    python3 << 'PYEOF'
import csv, sys

# ── Configuration ─────────────────────────────────────────────────────────
gene_table = '${cardio_genes_path}'
gene_tier  = '${gene_tier}'
panels_csv = '${panels_csv}'
gene_bed   = '${gene_bed_path}'
flank      = ${params.panel_flank}

# ── Map panel codes ───────────────────────────────────────────────────────
# In the gene table, the 'panels' column contains semicolon-separated values
# like "A;B" or "A;B;C"
selected_panels = set(p.strip().upper() for p in panels_csv.split(','))

# ── Determine tier thresholds ─────────────────────────────────────────────
if gene_tier == '1':
    max_tier = 1
elif gene_tier == '1-2':
    max_tier = 2
elif gene_tier == '1-3':
    max_tier = 3
else:
    print(f"WARNING: Unknown gene_tier '{gene_tier}', defaulting to 1-2", file=sys.stderr)
    max_tier = 2

# ── Read gene table and classify ─────────────────────────────────────────
gene_symbols_tier1 = set()
gene_symbols_extended = set()  # up to max_tier
gene_symbols_all = set()       # all in selected panels up to max_tier

with open(gene_table) as f:
    reader = csv.DictReader(f, delimiter='\\t')
    for row in reader:
        # Check panel membership
        panels_col = row.get('panels', '')
        gene_panels = set(p.strip().upper() for p in panels_col.split(';') if p.strip())

        if not gene_panels.intersection(selected_panels):
            continue

        # Check tier
        try:
            best_tier = int(row.get('best_tier', '4'))
        except (ValueError, TypeError):
            best_tier = 4

        if best_tier > max_tier:
            continue

        sym = row['approved_symbol']
        gene_symbols_all.add(sym)

        if best_tier <= max_tier:
            gene_symbols_extended.add(sym)
        if best_tier <= 1:
            gene_symbols_tier1.add(sym)

# ── Read whole-gene-span BED and filter by gene symbol ────────────────────
bed_entries = []
with open(gene_bed) as f:
    for line in f:
        if line.startswith('#') or not line.strip():
            continue
        parts = line.strip().split('\\t')
        if len(parts) < 4:
            continue
        # Name field: gene symbol (possibly with extra info after |)
        name = parts[3].split('|')[0].strip() if '|' in parts[3] else parts[3].strip()
        bed_entries.append((parts[0], int(parts[1]), int(parts[2]), name, line.strip()))

# ── Write filtered BEDs ──────────────────────────────────────────────────
with open('cardio_panel_core.bed', 'w') as fcore, \\
     open('cardio_panel_extended.bed', 'w') as fext, \\
     open('cardio_panel_all.bed', 'w') as fall:

    for chrom, start, end, name, raw_line in bed_entries:
        if name in gene_symbols_all:
            fall.write(raw_line + '\\n')
        if name in gene_symbols_extended:
            fext.write(raw_line + '\\n')
        if name in gene_symbols_tier1:
            fcore.write(raw_line + '\\n')

# ── Summary ───────────────────────────────────────────────────────────────
with open('panel_summary.tsv', 'w') as f:
    f.write('category\\tvalue\\n')
    f.write(f'gene_atlas_total\\t1162\\n')
    f.write(f'gene_tier\\t{gene_tier}\\n')
    f.write(f'max_tier\\t{max_tier}\\n')
    f.write(f'panels\\t{panels_csv}\\n')
    f.write(f'genes_tier1_core\\t{len(gene_symbols_tier1)}\\n')
    f.write(f'genes_extended\\t{len(gene_symbols_extended)}\\n')
    f.write(f'genes_all_selected\\t{len(gene_symbols_all)}\\n')

print(f"CardiacGeneAtlas panel BEDs generated:")
print(f"  Tier filter: {gene_tier} (max tier {max_tier})")
print(f"  Panels: {', '.join(sorted(selected_panels))}")
print(f"  Core (tier 1): {len(gene_symbols_tier1)} genes")
print(f"  Extended (up to tier {max_tier}): {len(gene_symbols_extended)} genes")
print(f"  All selected: {len(gene_symbols_all)} genes")

PYEOF

    # Sort BED files
    for bed in cardio_panel_core.bed cardio_panel_extended.bed cardio_panel_all.bed; do
        sort -k1,1V -k2,2n "\$bed" -o "\$bed"
    done
    """
}

// Filter VCF to CardiacGeneAtlas genes
process CARDIO_FILTER {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/cardio" }, mode: params.publish_mode

    input:
    tuple val(caller), path(vcf), path(idx)
    path core_bed
    path extended_bed

    output:
    tuple val(caller), path("cohort.${caller}.cardio_core.vcf.gz"),     emit: core_vcf
    tuple val(caller), path("cohort.${caller}.cardio_extended.vcf.gz"), emit: extended_vcf

    script:
    """
    # Core panel (tier 1 genes only)
    bcftools view \\
        --threads ${task.cpus} \\
        --regions-file ${core_bed} \\
        --output-type z \\
        --output cohort.${caller}.cardio_core.vcf.gz \\
        ${vcf}
    bcftools index --threads ${task.cpus} --csi cohort.${caller}.cardio_core.vcf.gz

    # Extended panel (up to configured tier)
    bcftools view \\
        --threads ${task.cpus} \\
        --regions-file ${extended_bed} \\
        --output-type z \\
        --output cohort.${caller}.cardio_extended.vcf.gz \\
        ${vcf}
    bcftools index --threads ${task.cpus} --csi cohort.${caller}.cardio_extended.vcf.gz
    """
}

// Convert cardiomyopathy VCF to TSV for reporting
process CARDIO_VCF_TO_TSV {
    tag "${caller}"
    label 'low'
    conda params.conda_env

    publishDir { "${params.outdir}/04_variants/${caller}/cardio" }, mode: params.publish_mode

    input:
    tuple val(caller), path(core_vcf)
    tuple val(caller2), path(ext_vcf)

    output:
    tuple val(caller), path("${caller}.cardio_core.tsv"),     emit: core_tsv
    tuple val(caller), path("${caller}.cardio_extended.tsv"), emit: extended_tsv

    script:
    """
    # Convert core VCF to TSV
    bcftools query \\
        --format '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO/ANN\\t[%SAMPLE\\t%GT\\t%AD\\t%DP\\n]' \\
        ${core_vcf} > ${caller}.cardio_core.tsv 2>/dev/null || \\
    bcftools query \\
        --format '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t[%SAMPLE\\t%GT\\n]' \\
        ${core_vcf} > ${caller}.cardio_core.tsv

    # Convert extended VCF to TSV
    bcftools query \\
        --format '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO/ANN\\t[%SAMPLE\\t%GT\\t%AD\\t%DP\\n]' \\
        ${ext_vcf} > ${caller}.cardio_extended.tsv 2>/dev/null || \\
    bcftools query \\
        --format '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t[%SAMPLE\\t%GT\\n]' \\
        ${ext_vcf} > ${caller}.cardio_extended.tsv
    """
}
