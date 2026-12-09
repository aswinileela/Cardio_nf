#!/usr/bin/env bash
# =============================================================================
# setup.sh — cardio_nf pipeline: install ALL software tools (one-time)
# =============================================================================
# Installs (into conda/mamba):
#   • nf          — Nextflow workflow engine
#   • cardio      — all analysis tools (samtools, bcftools, GATK, FreeBayes,
#                   pbmm2, minimap2, sniffles, mosdepth, snpEff, plink2, bedtools,
#                   miniwdl, R, python, …)
#   • deepvariant — GLnexus (joint genotyping for DeepVariant)
# Plus: snpEff jar (tools/snpEff) and the DeepVariant container image.
#
# NOT installed here (optional):
#   • Databases/reference — run ./download_databases.sh next.
#
# Usage:
#   bash setup.sh                 # full tool install (creates conda envs)
#   bash setup.sh --no-container  # skip pulling the DeepVariant container
# =============================================================================
set -euo pipefail

PIPELINE_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${PIPELINE_HOME}"

GREEN='\033[0;32m'; YELLOW='\033[1;33m'; RED='\033[0;31m'; CYAN='\033[0;36m'; NC='\033[0m'
info() { echo -e "${CYAN}[setup]${NC} $*"; }
ok()   { echo -e "${GREEN}[ ok ]${NC} $*"; }
warn() { echo -e "${YELLOW}[warn]${NC} $*"; }
die()  { echo -e "${RED}[fail]${NC} $*" >&2; exit 1; }

PULL_CONTAINER=1
[[ "${1:-}" == "--no-container" ]] && PULL_CONTAINER=0

NEXTFLOW_VERSION="26.04.4"
DEEPVARIANT_VERSION="1.10.0"

# ── 1. Locate or install conda/mamba ─────────────────────────────────────────
info "Locating conda/mamba ..."
CONDA_BASE=""
for c in "${HOME}/miniforge3" "${HOME}/mambaforge" "${HOME}/anaconda3" \
         "${HOME}/miniconda3" "/opt/miniforge3" "/opt/conda"; do
    [[ -f "${c}/etc/profile.d/conda.sh" ]] && { CONDA_BASE="$c"; break; }
done

if [[ -z "${CONDA_BASE}" ]]; then
    warn "No conda found. Installing Miniforge3 into \${HOME}/miniforge3 ..."
    ARCH="$(uname -m)"; OS="$(uname -s)"
    URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-${OS}-${ARCH}.sh"
    curl -fsSL "${URL}" -o /tmp/miniforge.sh || die "Miniforge download failed"
    bash /tmp/miniforge.sh -b -p "${HOME}/miniforge3" || die "Miniforge install failed"
    CONDA_BASE="${HOME}/miniforge3"
fi
info "Conda base: ${CONDA_BASE}"
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
[[ -f "${CONDA_BASE}/etc/profile.d/mamba.sh" ]] && source "${CONDA_BASE}/etc/profile.d/mamba.sh"
SOLVER="conda"; command -v mamba &>/dev/null && SOLVER="mamba"
ok "Using ${SOLVER} for environment solving"

have_env() { conda env list | grep -qE "(^|/)$1[[:space:]]"; }

# ── 2. nf env (Nextflow) ─────────────────────────────────────────────────────
if have_env nf; then ok "conda env 'nf' already exists"; else
    info "Creating 'nf' env (Nextflow ${NEXTFLOW_VERSION}) ..."
    ${SOLVER} create -y -n nf -c bioconda -c conda-forge "nextflow=${NEXTFLOW_VERSION}" \
        || ${SOLVER} create -y -n nf -c bioconda -c conda-forge nextflow
    ok "'nf' env created"
fi

# ── 3. cardio env (all analysis tools) ───────────────────────────────────────
if have_env cardio; then ok "conda env 'cardio' already exists"; else
    info "Creating 'cardio' env from envs/cardio.yml (this takes 10-20 min) ..."
    ${SOLVER} env create -n cardio -f envs/cardio.yml || die "cardio env creation failed"
    ok "'cardio' env created"
fi

# ── 4. deepvariant env (GLnexus joint genotyping) ────────────────────────────
if have_env deepvariant; then ok "conda env 'deepvariant' already exists"; else
    info "Creating 'deepvariant' env (glnexus for joint genotyping) ..."
    ${SOLVER} create -y -n deepvariant -c bioconda -c conda-forge glnexus \
        || warn "glnexus install failed — DeepVariant joint-genotyping (GLnexus) will be unavailable"
    ok "'deepvariant' env created"
fi

# ── 5. snpEff (standalone jar + snpEff.config) ───────────────────────────────
if [[ -f tools/snpEff/snpEff.jar ]]; then
    ok "snpEff already present at tools/snpEff/"
else
    info "Installing snpEff into tools/snpEff ..."
    mkdir -p tools
    curl -fsSL https://snpeff.blob.core.windows.net/versions/snpEff_latest_core.zip -o /tmp/snpEff.zip \
        || die "snpEff download failed"
    ( cd tools && unzip -q -o /tmp/snpEff.zip && rm -f /tmp/snpEff.zip )
    [[ -f tools/snpEff/snpEff.jar ]] || die "snpEff.jar not found after unzip"
    ok "snpEff installed (database GRCh38.99 is downloaded by download_databases.sh)"
fi

# ── 6. DeepVariant container ─────────────────────────────────────────────────
if [[ "${PULL_CONTAINER}" -eq 1 ]]; then
    if command -v docker &>/dev/null && docker info &>/dev/null 2>&1; then
        info "Pulling DeepVariant Docker image google/deepvariant:${DEEPVARIANT_VERSION} ..."
        docker pull "google/deepvariant:${DEEPVARIANT_VERSION}" || warn "Docker pull failed — pull it manually before running DeepVariant"
    elif command -v singularity &>/dev/null || command -v apptainer &>/dev/null; then
        info "Pre-building Singularity image for DeepVariant (HPC) ..."
        SING="$(command -v singularity || command -v apptainer)"
        mkdir -p "${HOME}/.singularity/nf-cache"
        "${SING}" pull "${HOME}/.singularity/nf-cache/deepvariant-${DEEPVARIANT_VERSION}.sif" \
            "docker://google/deepvariant:${DEEPVARIANT_VERSION}" || warn "Singularity pull failed — build it manually before running DeepVariant"
    else
        warn "Neither Docker nor Singularity found. Install one before running DeepVariant, or set run_deepvariant: false in config.yml"
    fi
fi

echo ""
ok "TOOL SETUP COMPLETE."
echo -e "  Next: ${CYAN}bash download_databases.sh${NC}   (reference genome + ClinVar + gnomAD + snpEff DB)"
echo -e "  Then: copy config.template.yml → config.yml, put data in data/, and ${CYAN}bash run_pipeline.sh${NC}"
