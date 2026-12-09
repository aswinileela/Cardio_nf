# Cardio_nf

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21024416.svg)](https://doi.org/10.5281/zenodo.21024416)

**Nextflow DSL2 pipeline for cardiomyopathy and cardiometabolic whole-genome sequencing analysis.**

Implements a 9-stage WGS workflow using the [CardiacGeneAtlas](https://github.com/aswinileela/CardiacGeneAtlas) (1,162 genes, 3 disease panels, 4 evidence tiers) for cardiac gene panel filtering.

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

## CardiacGeneAtlas Integration

The pipeline uses configurable gene panels and evidence tiers from CardiacGeneAtlas:

- **Panels**: A (Cardiomyopathy), B (Congenital/early-onset), C (Congenital heart disease)
- **Tiers**: 1 (Established), 2 (Moderate), 3 (Candidate), 4 (Disputed)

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
