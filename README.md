# Net_nf

[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.21024416.svg)](https://doi.org/10.5281/zenodo.21024416)

Network Utility — **Nextflow DSL2** version.

Network utility Nextflow wrapper.

> Original bash version: [Net](https://github.com/aswinileela/Net)

## Pipeline

```
Network check → results
```

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 23.10
- [Conda](https://docs.conda.io/) or [Singularity](https://sylabs.io/singularity/)

```bash
# Install Nextflow
conda env create -f environment.yaml
conda activate nextflow_env

# Or install directly
conda install -c bioconda -c conda-forge nextflow
```

## Quick Start

```bash
git clone https://github.com/aswinileela/Net_nf.git
cd Net_nf
nextflow run main.nf \
    -profile conda
```

## Parameters

| Parameter | Description |
|---|---|
| `--output_dir` | Output directory (default: `results`) |

## Profiles

| Profile | Description |
|---|---|
| `conda` | Auto-install tools via conda (recommended for local use) |
| `singularity` | Use Singularity containers |
| `slurm` | Submit jobs to a SLURM HPC cluster |
| `conda,slurm` | conda environments on a SLURM cluster |

## Resume

If a run fails, resume without recomputing completed steps:

```bash
nextflow run main.nf [params] -resume
```

## Output

```
results/
└── network_results.txt
```

## Citation

If you use this pipeline in your research, please cite:

Loganathan, A.L. (2026). Net_nf. Zenodo. https://doi.org/10.5281/zenodo.21024416

See [CITATION.cff](CITATION.cff) for more details.
