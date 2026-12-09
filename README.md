# Cardio_nf

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21024416.svg)](https://doi.org/10.5281/zenodo.21024416)

**Nextflow DSL2 pipeline for cardiomyopathy and cardiometabolic whole-genome sequencing analysis.**

Implements a 9-stage WGS workflow using the [CardiacGeneAtlas](https://github.com/aswinileela/CardiacGeneAtlas) (1,162 genes, 3 disease panels, 4 evidence tiers) for cardiac gene panel filtering.

## Pipeline Flowchart

### From Reads to Variants (Stages 1–5)

```mermaid
flowchart TD
    subgraph S1["1 · INPUT"]
        A1["PacBio HiFi<br/>BAM/FASTQ · ≥15× · >10 kb"]
        A2["ONT (Nanopore)<br/>FASTQ · ≥20× · R9/R10"]
        A3["Illumina NovaSeq<br/>FASTQ PE · ≥30× · 150 bp"]
    end

    subgraph S2["2 · QUALITY CONTROL"]
        B1["FastQC · fastp<br/>Read length, N50, quality"]
        B2["NanoStat · FastQC<br/>Pore quality, yield"]
        B3["FastQC · Trimmomatic<br/>Adapter trim + quality filter"]
    end

    subgraph S3["3 · ALIGN TO GRCh38"]
        C1["pbmm2<br/>(map-hifi)<br/>PacBio-native aligner"]
        C2["minimap2<br/>(map-ont)<br/>Long-read aligner"]
        C3["BWA-MEM2<br/>MarkDuplicates → BQSR"]
    end

    subgraph S4["4 · COVERAGE & QC"]
        D1["mosdepth — WGS depth + gene panel"]
        D2["samtools flagstat · idxstats"]
        D3["MultiQC"]
    end

    subgraph S5["5 · VARIANT CALLING"]
        E1["SNV / Indel<br/>GATK HaplotypeCaller · bcftools mpileup<br/>FreeBayes · DeepVariant · Clair3<br/><i>Consensus: ≥2 callers</i>"]
        E2["Structural Variants<br/>pbsv · Sniffles2 · Manta (Illumina)"]
        E3["CNV<br/>CNVkit (Illumina) · Spectre (ONT)"]
        E4["pbWDL<br/>HiFi-human-WGS-WDL v3.1"]
    end

    A1 --> B1 --> C1
    A2 --> B2 --> C2
    A3 --> B3 --> C3
    C1 --> S4
    C2 --> S4
    C3 --> S4
    S4 --> S5
```

### From Variants to a Clinical Report (Stages 6–9)

```mermaid
flowchart TD
    subgraph S6["6 · VARIANT ANNOTATION"]
        F1["snpEff GRCh38.99<br/>Functional effect"]
        F2["ClinVar<br/>Clinical significance"]
        F3["gnomAD v4.1<br/>Pop. AF · MAF filter"]
        F4["VEP<br/>Ensembl annotation"]
    end

    subgraph S7["7 · CLINICAL CLASSIFICATION"]
        G1["ACMG/AMP 2015 — 11 criteria<br/>PVS1 · PS4 · PM1 · PM2 · PM4 · PP2 · PP3 · BA1 · BS1 · BP4 · BP7"]
        G2["→ Pathogenic · Likely pathogenic · VUS · Likely benign · Benign<br/><i>PP5 and BP6 not used, per ClinGen SVI (2018)</i>"]
    end

    subgraph S8["8 · GENE PANEL FILTER"]
        H1["CardiacGeneAtlas<br/>1,162 genes · 3 panels · 4 tiers<br/>Configurable: tier 1 / 1-2 / 1-3"]
    end

    subgraph S9["9 · OUTPUT"]
        I1["HTML report"]
        I2["Word (.docx)"]
        I3["Supp. tables (XLSX)"]
        I4["Per-sample VCF"]
        I5["R figures (PDF + PNG)"]
    end

    S6 --> G1 --> G2 --> S8 --> S9
    F1 --- F2 --- F3 --- F4
```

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

```mermaid
flowchart LR
    P1["1 · Download<br/>11 public databases"] --> P2["2 · Standardise<br/>Disease scope &<br/>HGNC gene names"]
    P2 --> P3["3 · Search<br/>PubMed + Europe PMC<br/>(PRISMA 2020)"]
    P3 --> P4["4 · Screen<br/>Automated paper<br/>screening"]
    P4 --> P5["5 · Grade<br/>Combine evidence,<br/>assign tiers"]
    P5 --> P6["6 · Export<br/>Gene lists, BED files,<br/>Excel, web viewer"]
```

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
