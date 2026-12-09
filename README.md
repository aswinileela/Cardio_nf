# Cardio_nf

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21024416.svg)](https://doi.org/10.5281/zenodo.21024416)

A production-ready **Nextflow DSL2** pipeline for whole-genome sequencing analysis of inherited cardiomyopathies and cardiometabolic disorders. It takes raw reads (FASTQ/BAM) from any of the three major sequencing platforms — **PacBio HiFi**, **Illumina**, or **Oxford Nanopore** — and produces a self-contained clinical-grade HTML report with variant tables, ACMG/AMP classification, QC metrics, and polygenic risk scores.

The pipeline uses a multi-caller consensus approach (GATK HaplotypeCaller, bcftools, FreeBayes, DeepVariant) requiring variants to be detected by ≥2 independent callers, then filters them through the [CardiacGeneAtlas](https://github.com/aswinileela/CardiacGeneAtlas) — a curated panel of 1,162 genes across 3 disease panels with 4 evidence tiers — for clinical prioritisation.

📊 **[View Example Results](https://aswinileela.github.io/Cardio_nf/CardioNF-HPRC9_20261210_report.html)** — 9-sample HPRC PacBio HiFi validation cohort

---

## Pipeline Flowchart

### Phase 1: From Reads to Variants (Stages 1–5)

![Phase 1: From Reads to Variants](docs/pipeline_phase1.png)

### Phase 2: From Variants to a Clinical Report (Stages 6–9)

![Phase 2: From Variants to a Clinical Report](docs/pipeline_phase2.png)

## Pipeline Stages

| Stage | Module(s) | Description |
|-------|-----------|-------------|
| 1. INPUT | `01_input_check` | Input validation, BAM/FASTQ detection |
| 2. QC | `02_qc`, `02_trim` | Quality control (FastQC, NanoStat), adapter trimming (fastp, Porechop) |
| 3. ALIGN | `03a-e` | Alignment to GRCh38 — PacBio (pbmm2), Illumina (BWA-MEM2), ONT (minimap2), BQSR |
| 4. COVERAGE | `04_coverage` | Depth analysis (mosdepth), flagstat, panel coverage |
| 5. VARIANT CALLING | `05a-i` | Multi-caller: GATK HC, bcftools, FreeBayes, DeepVariant, Clair3; SV: Sniffles2, Manta, pbsv; CNV: CNVkit, Spectre |
| 6. ANNOTATION | `06a-b` | snpEff, VEP, ClinVar, gnomAD v4.1 |
| 7. CLASSIFICATION | `07_acmg` | ACMG/AMP 2015 pathogenicity classification |
| 8. GENE PANEL FILTER | `08_cardio` | CardiacGeneAtlas filtering by tier and panel |
| 9. OUTPUT | Report | Deterministic HTML/DOCX report with variant tables, QC plots, PRS |

## Supported Platforms

- **PacBio HiFi** — pbmm2 alignment, pbsv + Sniffles2 SV calling, DeepVariant
- **Illumina** — BWA-MEM2, BQSR, GATK HC, bcftools, FreeBayes, DeepVariant, Manta, CNVkit
- **Oxford Nanopore** — minimap2, Clair3, Sniffles2, Spectre

---

## CardiacGeneAtlas: How the Gene List Was Built

The pipeline's gene panel comes from [CardiacGeneAtlas](https://github.com/aswinileela/CardiacGeneAtlas) — a curated database of genes linked to inherited heart disease. Every gene–disease association is graded by the strength of its evidence.

### Three Disease Panels

| Panel | Disease Area | Description | Genes (Tier 1–2) |
|-------|-------------|-------------|:-----------------:|
| **A** | Cardiomyopathy | Heart-muscle disease starting in adulthood: DCM, HCM, RCM, ACM, LVNC | 135 |
| **B** | Congenital & early-onset cardiomyopathy | Heart-muscle disease starting before birth or in childhood, plus syndromic, metabolic and mitochondrial forms | 218 |
| **C** | Congenital heart disease | Structural heart defects present at birth, isolated and syndromic, including heterotaxy | 246 |

### Four Evidence Tiers

| Tier | Label | Criteria | Genes | Use |
|:----:|-------|----------|:-----:|-----|
| 1 | **Established** | ClinGen / G2P Definitive or Strong | 114 | Clinical |
| 2 | **Moderate** | ClinGen Moderate, PanelApp green, Orphanet causal | 328 | Clinical |
| 3 | **Candidate** | Limited evidence, PanelApp amber, literature only | 691 | Research |
| 4 | **Disputed** | Refuted or disputed | 29 | Not reported |

### Six-Step Automated Pipeline

The gene list was assembled through a six-step automated pipeline:

![CardiacGeneAtlas Six-Step Pipeline](docs/cardiacgeneatlas_pipeline.svg)

**Data sources** (11 public databases):
ClinGen, PanelApp UK, PanelApp Australia, Gene2Phenotype, Orphanet, GeneReviews, HPO, ClinVar, HGNC, Ensembl, NCBI Gene.

**Literature screening** (PRISMA 2020; [Page et al., BMJ 2021](https://doi.org/10.1136/bmj.n71)):
- 254,894 records found across PubMed and Europe PMC
- 141,239 unique records after deduplication
- 113,655 duplicates removed
- 100,777 excluded by automated screening (71%)
- 32,622 flagged for human review
- 7,840 provisionally included

### What the Atlas Delivers

| Deliverable | Description |
|-------------|-------------|
| **Gene lists** | Per panel and tier (TXT, BED, TSV, JSON) |
| **Exon BED files** | MANE Select transcripts, GRCh38 (exact and ±20 bp padded) |
| **Target regions** | 2.5 Mb merged targets (±20 bp padding) |
| **CNV regions** | 24 CNV intervals for copy-number analysis |
| **Master gene table** | 1,162 genes with full metadata (`cardiac_pipeline_gene_table.tsv`) |
| **PRISMA 2020 report** | Flow diagram and checklist |

### Pipeline Integration

This pipeline ships the CardiacGeneAtlas `pipeline_package` in `assets/`:

```
assets/
├── cardiac_pipeline_gene_table.tsv     # Master table (1,162 genes)
├── genes/                              # Per-panel, per-tier gene lists
│   ├── panelA_cardiomyopathy_tier1.txt
│   ├── panelA_cardiomyopathy_tier1-2.txt
│   ├── ...
│   └── all_cardiac_tier1-3.txt
├── bed/                                # Pre-built GRCh38 BED files
│   ├── exons_MANE_or_canonical_GRCh38_pad20.bed
│   ├── genes_whole_span_GRCh38.bed
│   ├── targets_merged_pad20.bed
│   └── cnv_regions_GRCh38.bed
└── MANIFEST.json
```

At runtime, `08_cardio.nf` reads `cardiac_pipeline_gene_table.tsv`, filters by the configured `gene_tier` and `panels`, and uses the pre-built BED files to extract cardiac variants from the annotated VCFs.

---

## Configuration

Configuration in `config.yml`:
```yaml
gene_tier: "1-2"              # 1 | 1-2 | 1-3
panels: ["A", "B", "C"]       # any subset of A, B, C
```

## Quick Start

```bash
# 1. Install tools
bash setup.sh

# 2. Download reference databases
bash download_databases.sh

# 3. Edit config.yml (set paths, platform, samples)
nano config.yml

# 4. Run pipeline
bash run_pipeline.sh
```

## Parameters

Key parameters in `config.yml`:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `platform` | `pacbio` | Sequencing platform: `pacbio`, `illumina`, `ont` |
| `reference` | — | Path to GRCh38 reference FASTA |
| `gene_tier` | `1-2` | Evidence tier filter: `1`, `1-2`, `1-3` |
| `panels` | `[A, B, C]` | Disease panels to include |
| `callers` | `[gatk, bcftools, freebayes]` | Variant callers to run |
| `run_deepvariant` | `true` | Enable DeepVariant (requires Docker) |
| `run_sv` | `true` | Enable structural variant calling |
| `run_cnv` | `true` | Enable copy number analysis |
| `run_vep` | `false` | Enable VEP annotation (requires cache) |

## Output Structure

```
results/
├── 00_precheck/        # Environment validation
├── 01_qc/              # FastQC, NanoStat reports
├── 02_alignment/       # Sorted, indexed BAMs
├── 03_coverage/        # mosdepth depth stats, panel coverage
├── 04_variants/        # Per-caller VCFs (GATK, bcftools, FB, DV, Clair3)
├── 05_annotation/      # snpEff + VEP annotated VCFs
├── 06_cardio/          # Panel-filtered VCFs and TSVs
├── 07_reports/         # HTML/DOCX reports with figures
├── 08_sv/              # Structural variant calls
└── 09_popgen/          # PCA + polygenic risk scores
```

## Profiles

```bash
nextflow run main.nf -profile conda         # Local with conda
nextflow run main.nf -profile conda,slurm   # HPC with SLURM
nextflow run main.nf -profile singularity    # Singularity containers
```

## Citation

If you use this pipeline, please cite:

> Loganathan, A.L. (2026). *Cardio_nf: Nextflow pipeline for cardiac WGS analysis*. DOI: [10.5281/zenodo.21024416](https://doi.org/10.5281/zenodo.21024416)

See `CITATION.cff` for more details.

## License

MIT License — see [LICENSE](LICENSE).
