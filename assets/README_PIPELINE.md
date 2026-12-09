# Pipeline package: cardiac gene panels for a HiFi -> clinical pipeline
Built by `scripts/33_pipeline_package.py` from the CardiacGeneAtlas database (v1.0 PROVISIONAL). Reference: **GRCh38**, Ensembl release 116 annotation. Covers **all** atlas genes: Panel A cardiomyopathy, Panel B congenital/early-onset cardiomyopathy, Panel C congenital heart disease.

## What is in here
| Path | Contents |
|---|---|
| `genes/{panelA_cardiomyopathy,panelB_congenital_early_onset_cardiomyopathy,panelC_congenital_heart_disease,all_cardiac}_{tier1,tier1-2,tier1-3}.txt` | HGNC symbols, one per line. `tier1` = Established; `tier1-2` = + Moderate (recommended for the main analysis); `tier1-3` = + Candidate. Disputed/refuted (Tier 4) is never included. |
| `genes/mitochondrial_genome_genes.txt` | The 26 mitochondrial-genome genes (need separate mtDNA calling). |
| `cardiac_pipeline_gene_table.tsv` | One row per gene (1,162; `in_cardiac_master_list` marks the 1,133 with Tier 1-3 support): IDs, GRCh38 span, best tier, groups per tier, panels (A/B/C), inheritance (union across sources), ClinGen classifications, database disease labels, transcript used. |
| `bed/exons_MANE_or_canonical_GRCh38_exact.bed` | Exons of one transcript per gene (MANE Select; Ensembl canonical if no MANE). Name = `SYMBOL|ENST|exonN`. |
| `bed/exons_MANE_or_canonical_GRCh38_pad20.bed` | Same, +/-20 bp. |
| `bed/targets_merged_pad20.bed` | The +/-20 bp exons merged into non-overlapping targets (name = gene list). Use for coverage and for restricting calling/reporting. |
| `bed/genes_whole_span_GRCh38.bed` | Whole-gene spans (for SV/CNV overlap). |
| `bed/cnv_regions_GRCh38.bed` | 24 intervals (17 distinct ISCA-numbered regions; identical intervals collapsed, numerically sorted) from PanelApp region entities (UK and Australia); none comes from the ClinGen region file. Several are multisystem syndromes, not cardiac-specific. Kept separate from gene lists. |
| `MANIFEST.json` | SHA-256 of every file, counts, build time. |
BED files are 0-based half-open, chr-prefixed (`chrM` for mtDNA). To make other tier/panel/padding combinations, use the web viewer's *Use in your pipeline* page (`web/index.html`).

## Suggested use (adapt to your pipeline)
1. Align HiFi reads to GRCh38; report coverage over `targets_merged_pad20.bed`.
2. Call small variants (genome-wide or inside the targets); restrict clinical reporting to the chosen gene list.
3. Call SVs/CNVs; intersect with `genes_whole_span_GRCh38.bed` and `cnv_regions_GRCh38.bed`.
4. Call mtDNA separately if using the MT genes.
5. Annotate, then join to `cardiac_pipeline_gene_table.tsv` by symbol or Ensembl ID. Apply ACMG/AMP classification in your own pipeline; use tier as gene-disease evidence and the inheritance column to check zygosity.
6. Main report: Tier 1-2 for the relevant panel (A adult cardiomyopathy, B paediatric/neonatal, C CHD). Tier 3 only as a separate candidate list.

## Limits
Gene-disease validity only; it does not classify variants. PROVISIONAL: automated, not human-verified. Inheritance is a union across sources and disease groups, so check it per disease. Genes were chosen from public databases only (OMIM etc. not used).

Inheritance column: parsed from source strings; X-linked is decided first (X-linked strings also mention mono/biallelic in females); 'AD/AR' means dominant and/or recessive reported (for example 'BOTH monoallelic and biallelic', or different diseases). About 39% of master genes have `unknown` inheritance (no source gave it) - do not read `unknown` as 'any'.
