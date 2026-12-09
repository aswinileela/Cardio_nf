#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — IJN Cardiomyopathy & Cardiometabolic WGS Pipeline (cardio_nf)
# =============================================================================
# National Heart Institute (IJN) · Monash University Malaysia
# Supports: PacBio HiFi · Illumina NovaSeq · Oxford Nanopore Technology · GRCh38.p14
#
# Usage:
#   bash run_pipeline.sh                      # full run with defaults from config.yml
#   bash run_pipeline.sh --resume             # resume Nextflow from last checkpoint
#   bash run_pipeline.sh --only-report        # regenerate HTML + Word report only
#   bash run_pipeline.sh --only-figures       # regenerate R figures + tables only
#   bash run_pipeline.sh --check              # pre-flight validation only
#   bash run_pipeline.sh --platform illumina  # override platform from config.yml
#   bash run_pipeline.sh --config config_test10.yml   # use alternate config
# =============================================================================

set -euo pipefail

# ── Paths ─────────────────────────────────────────────────────────────────────
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # auto-detects script location
RESULTS_DIR="${PIPELINE_DIR%/pipeline}"                          # default: parent of pipeline dir
CONFIG_FILE="${PIPELINE_DIR}/config.yml"
NEXTFLOW_ENV="nf"       # conda env name that has Nextflow installed
CARDIO_ENV="cardio"     # conda env name with all analysis tools
REPORT_ENV="cardio"
R_ENV="cardio"
LOG_DIR="${RESULTS_DIR}/pipeline_info"
TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
RESUME=""
ONLY_REPORT=false
ONLY_FIGURES=false
CHECK_ONLY=false
PLATFORM_OVERRIDE=""
FORCE=false

# ── Colours ───────────────────────────────────────────────────────────────────
RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'
BLUE='\033[0;34m'; CYAN='\033[0;36m'; BOLD='\033[1m'; NC='\033[0m'

info()  { echo -e "${BLUE}[INFO]${NC}  $*"; }
ok()    { echo -e "${GREEN}[OK]${NC}    $*"; }
warn()  { echo -e "${YELLOW}[WARN]${NC}  $*"; }
error() { echo -e "${RED}[ERROR]${NC} $*" >&2; }
step()  { echo -e "\n${CYAN}${BOLD}══════════════════════════════════════${NC}"; \
          echo -e "${CYAN}${BOLD}  $*${NC}"; \
          echo -e "${CYAN}${BOLD}══════════════════════════════════════${NC}"; }

# ── Parse args ────────────────────────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        --resume)           RESUME="-resume"; shift ;;
        --session)          RESUME="-resume $2"; shift 2 ;;
        --only-report)      ONLY_REPORT=true; shift ;;
        --only-figures)     ONLY_FIGURES=true; shift ;;
        --check)            CHECK_ONLY=true; shift ;;
        --config)           CONFIG_FILE="$2"; shift 2 ;;
        --results)          RESULTS_DIR="$2"; shift 2 ;;
        --platform)         PLATFORM_OVERRIDE="$2"; shift 2 ;;
        --force)            FORCE=true; shift ;;
        -h|--help)
            cat <<EOF
Usage: $0 [OPTIONS]

Options:
  --resume            Resume Nextflow pipeline from last checkpoint
  --only-report       Regenerate HTML + Word report without re-running pipeline
  --only-figures      Regenerate R figures and supplementary tables only
  --check             Run pre-flight validation only (no pipeline execution)
  --platform STR      Override platform: pacbio | illumina | ont
  --config FILE       Path to config.yml (default: ${CONFIG_FILE})
  --results DIR       Results output directory (default: from config.yml)
  --force             Proceed even if pre-flight checks fail
  -h, --help          Show this help message
EOF
            exit 0 ;;
        *) error "Unknown argument: $1"; exit 1 ;;
    esac
done

# ── Banner ────────────────────────────────────────────────────────────────────
echo ""
echo -e "${BOLD}╔══════════════════════════════════════════════════════════════════╗${NC}"
echo -e "${BOLD}║  IJN Cardiomyopathy & Cardiometabolic WGS Pipeline v1.0          ║${NC}"
echo -e "${BOLD}║  CardiacGeneAtlas · PacBio HiFi · Illumina · ONT · No AI        ║${NC}"
echo -e "${BOLD}╚══════════════════════════════════════════════════════════════════╝${NC}"
echo ""
info "Pipeline:  ${PIPELINE_DIR}"
info "Config:    ${CONFIG_FILE}"
info "Timestamp: ${TIMESTAMP}"
[[ -n "${RESUME}" ]] && info "Mode:      RESUME (reusing cached results)"

# ── Source conda / mamba ──────────────────────────────────────────────────────
step "Environment Setup"

_CONDA_BASE=""
for _candidate in \
    "${HOME}/miniforge3" \
    "${HOME}/mambaforge" \
    "${HOME}/anaconda3" \
    "${HOME}/miniconda3" \
    "/opt/miniforge3" \
    "/opt/conda"
do
    if [[ -f "${_candidate}/etc/profile.d/conda.sh" ]]; then
        _CONDA_BASE="${_candidate}"
        break
    fi
done

if [[ -z "${_CONDA_BASE}" ]]; then
    error "conda/mamba not found. Install Miniforge3 via setup/00_setup.sh"
    exit 1
fi

source "${_CONDA_BASE}/etc/profile.d/conda.sh"

if [[ -f "${_CONDA_BASE}/etc/profile.d/mamba.sh" ]]; then
    source "${_CONDA_BASE}/etc/profile.d/mamba.sh"
    ok "Using mamba (fast solver)"
else
    ok "Using conda (mamba not available)"
fi

ok "Conda base: ${_CONDA_BASE}"

if ! conda env list | grep -q "^${NEXTFLOW_ENV}[[:space:]]"; then
    error "Conda environment '${NEXTFLOW_ENV}' not found."
    info  "Create it with: mamba create -n nf -c bioconda nextflow -y"
    exit 1
fi
ok "Conda environment '${NEXTFLOW_ENV}' found"

# ── Read platform and outdir from config.yml ──────────────────────────────────
PLATFORM="${PLATFORM_OVERRIDE}"
if [[ -z "${PLATFORM}" ]]; then
    PLATFORM=$(grep -E '^platform:' "${CONFIG_FILE}" | awk -F'"' '{print $2}' | tr -d '[:space:]')
    PLATFORM="${PLATFORM:-pacbio}"
fi

OUTDIR=$(grep -E '^outdir:' "${CONFIG_FILE}" | awk -F'"' '{print $2}')
RESULTS_DIR="${OUTDIR:-${RESULTS_DIR}}"
LOG_DIR="${RESULTS_DIR}/pipeline_info"

SAMPLESHEET=$(grep -E '^samplesheet:' "${CONFIG_FILE}" | awk -F'"' '{print $2}')

info "Platform: ${PLATFORM}"
info "Results:  ${RESULTS_DIR}"

if [[ "${PLATFORM}" != "pacbio" && "${PLATFORM}" != "illumina" && "${PLATFORM}" != "ont" ]]; then
    error "Invalid platform '${PLATFORM}'. Must be 'pacbio', 'illumina', or 'ont'."
    exit 1
fi

# ── Pre-flight checks ─────────────────────────────────────────────────────────
step "Pre-flight Validation"

REF=$(grep -E '^ref:' "${CONFIG_FILE}" | head -1 | awk -F'"' '{print $2}')
INPUT_DIR=$(grep -E '^input_dir:' "${CONFIG_FILE}" | awk -F'"' '{print $2}')

if [[ ! -f "${REF}" ]]; then
    warn "Reference genome not found: ${REF}"
else
    ok "Reference genome: $(basename ${REF})"
fi

if [[ -n "${INPUT_DIR}" && -d "${INPUT_DIR}" ]]; then
    if [[ "${PLATFORM}" == "pacbio" ]]; then
        N_FILES=$(find "${INPUT_DIR}" \( -name "*.bam" -o -name "*.fastq.gz" -o -name "*.fq.gz" \) 2>/dev/null | wc -l)
    else
        N_FILES=$(find "${INPUT_DIR}" \( -name "*.bam" -o -name "*.fastq.gz" -o -name "*.fq.gz" -o -name "*.cram" \) 2>/dev/null | wc -l)
    fi
    [[ "${N_FILES:-0}" -eq 0 ]] && warn "No input files found in ${INPUT_DIR}" \
                                 || ok "Found ${N_FILES} input file(s) in ${INPUT_DIR}"
fi

PARENT_DIR="$(dirname "${RESULTS_DIR}")"
if [[ -d "${PARENT_DIR}" ]]; then
    AVAIL_GB=$(df -BG "${PARENT_DIR}" 2>/dev/null | tail -1 | awk '{gsub(/G/,"",$4); print int($4)}')
    if [[ "${AVAIL_GB:-0}" -lt 200 ]]; then
        warn "Available disk: ${AVAIL_GB:-?}GB — recommend ≥500GB for large WGS cohorts"
    else
        ok "Disk space: ${AVAIL_GB}GB available"
    fi
fi

if ! conda env list | grep -q "^${CARDIO_ENV}[[:space:]]"; then
    error "Conda environment '${CARDIO_ENV}' not found."
    info  "Create it with: mamba env create -f ${PIPELINE_DIR}/envs/cardio.yml"
    exit 1
fi
ok "Conda environment '${CARDIO_ENV}' found"

if [[ "${PLATFORM}" == "pacbio" ]]; then
    conda run -n "${CARDIO_ENV}" pbmm2 --version &>/dev/null && ok "pbmm2 found" || warn "pbmm2 not found in ${CARDIO_ENV} env"
    conda run -n "${CARDIO_ENV}" sniffles --version &>/dev/null && ok "Sniffles2 found" || warn "Sniffles2 not found in ${CARDIO_ENV} env"
elif [[ "${PLATFORM}" == "illumina" ]]; then
    conda run -n "${CARDIO_ENV}" bwa-mem2 version &>/dev/null && ok "BWA-MEM2 found" || warn "BWA-MEM2 not found in ${CARDIO_ENV} env"
    conda run -n "${CARDIO_ENV}" fastp --version &>/dev/null && ok "fastp found" || warn "fastp not found in ${CARDIO_ENV} env"
elif [[ "${PLATFORM}" == "ont" ]]; then
    conda run -n "${CARDIO_ENV}" minimap2 --version &>/dev/null && ok "minimap2 found" || warn "minimap2 not found in ${CARDIO_ENV} env"
    conda run -n "${CARDIO_ENV}" sniffles --version &>/dev/null && ok "Sniffles2 found" || warn "Sniffles2 not found in ${CARDIO_ENV} env"
fi

conda run -n "${CARDIO_ENV}" bcftools --version &>/dev/null && ok "bcftools found" || warn "bcftools not found in ${CARDIO_ENV} env"

if conda run -n "${CARDIO_ENV}" gatk --version &>/dev/null; then
    GATK_VER=$(conda run -n "${CARDIO_ENV}" gatk --version 2>&1 | grep "^The Genome" | awk '{print $NF}')
    ok "GATK found: ${GATK_VER}"
else
    warn "GATK not found in '${CARDIO_ENV}' env — install with: conda install -n ${CARDIO_ENV} -c bioconda gatk4"
fi

if ! conda run -n cardio python3 "${PIPELINE_DIR}/scripts/00_check_env.py" --config "${CONFIG_FILE}"; then
    if [[ "${FORCE}" == "true" ]]; then
        warn "Pre-flight checks failed (see above) — continuing anyway due to --force"
    else
        error "Pre-flight checks failed (see above)."
        error "Fix the flagged paths/tools before running a batch, or pass --force to proceed anyway."
        exit 1
    fi
fi

if [[ "${CHECK_ONLY}" == "true" ]]; then
    ok "Pre-flight check complete."
    exit 0
fi

# ── Setup result directories (numbered) ───────────────────────────────────────
step "Setup Result Directories"

mkdir -p \
    "${RESULTS_DIR}/pipeline_info" \
    "${RESULTS_DIR}/01_qc/figures" \
    "${RESULTS_DIR}/01_qc/tables" \
    "${RESULTS_DIR}/02_aligned" \
    "${RESULTS_DIR}/03_coverage" \
    "${RESULTS_DIR}/04_variants/gatk" \
    "${RESULTS_DIR}/04_variants/bcftools" \
    "${RESULTS_DIR}/04_variants/freebayes" \
    "${RESULTS_DIR}/04_variants/deepvariant" \
    "${RESULTS_DIR}/04_variants/consensus/figures" \
    "${RESULTS_DIR}/04_variants/consensus/tables" \
    "${RESULTS_DIR}/05_svs" \
    "${RESULTS_DIR}/06_cnv" \
    "${RESULTS_DIR}/07_reports/cardio/figures" \
    "${RESULTS_DIR}/07_reports/cardio/tables"
ok "Directories created under ${RESULTS_DIR}"

# ── Only-figures mode ─────────────────────────────────────────────────────────
if [[ "${ONLY_FIGURES}" == "true" ]]; then
    step "R Figures and Supplementary Tables (standalone re-run)"
    conda run -n "${R_ENV}" Rscript "${PIPELINE_DIR}/scripts/R/01_qc_plots.R"     "${RESULTS_DIR}"
    conda run -n "${R_ENV}" Rscript "${PIPELINE_DIR}/scripts/R/02_variant_plots.R" "${RESULTS_DIR}"
    conda run -n "${R_ENV}" Rscript "${PIPELINE_DIR}/scripts/R/03_cardio_plots.R"  "${RESULTS_DIR}" "${PIPELINE_DIR}/assets/cardiac_pipeline_gene_table.tsv"
    conda run -n "${R_ENV}" Rscript "${PIPELINE_DIR}/scripts/R/04_tables.R"        "${RESULTS_DIR}" "${PIPELINE_DIR}/assets/cardiac_pipeline_gene_table.tsv" "${PIPELINE_DIR}/config.yml"
    ok "R figures → ${RESULTS_DIR}/01_qc/figures/  04_variants/consensus/figures/  07_reports/"
    exit 0
fi

# ── Only-report mode ──────────────────────────────────────────────────────────
if [[ "${ONLY_REPORT}" == "true" ]]; then
    step "Report Generation (re-run only)"
    conda run -n "${REPORT_ENV}" python3 "${PIPELINE_DIR}/scripts/05_report.py" \
        --results  "${RESULTS_DIR}" \
        --config   "${CONFIG_FILE}" \
        --cardio   "${PIPELINE_DIR}/assets/cardiac_pipeline_gene_table.tsv" \
        --outdir   "${RESULTS_DIR}/07_reports" \
        2>&1 | tee "${LOG_DIR}/report_${TIMESTAMP}.log"
    ok "Report → ${RESULTS_DIR}/07_reports/"
    exit 0
fi

# ── Progress watcher ──────────────────────────────────────────────────────────
# Runs in background, prints a status update every 2 minutes showing which
# numbered output directories have been populated.
_start_progress_watcher() {
    local outdir="$1"
    local n_samples="$2"
    (
        sleep 90
        while true; do
            ts=$(date +"%H:%M:%S")
            echo ""

            # Exit watcher if Nextflow is no longer running
            if ! pgrep -f "nextflow run" > /dev/null 2>&1; then
                echo -e "${RED}[${ts}] ── Pipeline STOPPED / FAILED ──────────────────${NC}"
                echo -e "  ${RED}Nextflow is not running.${NC} Check the log for errors:"
                echo -e "  ${YELLOW}tail -50 ${NF_LOG}${NC}"
                echo -e "${RED}──────────────────────────────────────────────────${NC}"
                break
            fi

            echo -e "${CYAN}[${ts}] ── Pipeline progress (${n_samples} samples) ──────${NC}"

            # Count-aware check: shows n/total for per-sample stages
            _count_stage() {
                local dir="$1" label="$2" pattern="$3" total="$4"
                local n
                n=$(find "${outdir}/${dir}" -name "${pattern}" 2>/dev/null | wc -l)
                if [[ "${n}" -ge "${total}" ]]; then
                    echo -e "  ${GREEN}[DONE]${NC}  ${label} (${n}/${total})"
                elif [[ "${n}" -gt 0 ]]; then
                    echo -e "  ${YELLOW}[....] ${NC} ${label} (${n}/${total} done)"
                else
                    echo -e "  ${YELLOW}[wait]${NC}  ${label}"
                fi
            }

            # Single-output stages (present = done)
            _any_stage() {
                local dir="$1" label="$2"
                if find "${outdir}/${dir}" -maxdepth 3 -type f 2>/dev/null | grep -q .; then
                    echo -e "  ${GREEN}[DONE]${NC}  ${label}"
                else
                    echo -e "  ${YELLOW}[wait]${NC}  ${label}"
                fi
            }

            _count_stage "01_qc/nanostat" "QC / NanoStat"       "*.nanostat.txt" "${n_samples}"
            _count_stage "02_aligned"     "Alignment (pbmm2)"   "*.bam"          "${n_samples}"
            _count_stage "03_coverage"    "Coverage (mosdepth)" "*.mosdepth*"    "${n_samples}"

            # Variant calling — check final merged output for each enabled caller
            _var_done=0; _var_total=0; _var_active=""
            for _caller_vcf in \
                "04_variants/gatk/cohort.gatk.filtered.vcf.gz" \
                "04_variants/bcftools/cohort.bcftools.filtered.vcf.gz" \
                "04_variants/freebayes/cohort.freebayes.filtered.vcf.gz"
            do
                _caller=$(echo "${_caller_vcf}" | cut -d/ -f2)
                if [[ -f "${outdir}/${_caller_vcf}" ]]; then
                    (( _var_done++ )) || true
                    _var_active+="${_caller}:done  "
                else
                    # check if any per-sample work is in progress
                    _partial=$(find "${outdir}/04_variants/${_caller}" -name "*.vcf.gz" 2>/dev/null | wc -l)
                    [[ "${_partial}" -gt 0 ]] && _var_active+="${_caller}:running(${_partial})  "
                fi
                (( _var_total++ )) || true
            done
            if [[ "${_var_done}" -ge "${_var_total}" ]]; then
                echo -e "  ${GREEN}[DONE]${NC}  Variant calling (${_var_done}/${_var_total} callers)"
            elif [[ "${_var_done}" -gt 0 ]]; then
                echo -e "  ${YELLOW}[....]${NC}  Variant calling (${_var_done}/${_var_total} callers — ${_var_active})"
            else
                echo -e "  ${YELLOW}[....]${NC}  Variant calling (0/${_var_total} — ${_var_active:-waiting...})"
            fi

            # Structural variants — check final cohort VCF
            _sv_done=0; _sv_total=0
            [[ -f "${outdir}/05_svs/cohort.sniffles.vcf.gz" ]] && (( _sv_done++ )) || true; (( _sv_total++ )) || true
            [[ -f "${outdir}/05_svs/pbsv/cohort.pbsv.vcf.gz" ]] && (( _sv_done++ )) || true; (( _sv_total++ )) || true
            if [[ "${_sv_done}" -ge "${_sv_total}" ]]; then
                echo -e "  ${GREEN}[DONE]${NC}  Structural variants (${_sv_done}/${_sv_total} callers)"
            elif [[ "${_sv_done}" -gt 0 ]]; then
                echo -e "  ${YELLOW}[....]${NC}  Structural variants (${_sv_done}/${_sv_total} callers)"
            else
                echo -e "  ${YELLOW}[wait]${NC}  Structural variants"
            fi

            _any_stage   "06_cnv"         "Copy number variants"

            # Reports — only DONE when the HTML report exists
            if find "${outdir}/07_reports" -name "*.html" 2>/dev/null | grep -q .; then
                echo -e "  ${GREEN}[DONE]${NC}  Reports & R figures"
            else
                echo -e "  ${YELLOW}[wait]${NC}  Reports & R figures"
            fi

            # Show active tools
            _active=$(ps aux 2>/dev/null \
                | grep -E "pbmm2|minimap2|bwa-mem2|gatk|bcftools|sniffles|miniwdl|freebayes|mosdepth|NanoStat|samtools" \
                | grep -v grep \
                | awk '{print $11}' \
                | xargs -I{} basename {} 2>/dev/null \
                | sort -u | tr '\n' '  ' || true)
            [[ -n "${_active}" ]] && echo -e "  ${BOLD}Active:${NC} ${_active}"

            # Stall watchdog — flag (don't kill) any Nextflow task whose
            # .command.log/.command.out hasn't grown in STALL_THRESHOLD seconds,
            # so a hang is visible within minutes instead of only after Nextflow's
            # own polling eventually aborts the whole session hours/days later.
            STALL_THRESHOLD=10800  # 3 hours
            _now=$(date +%s)
            for _pid in $(ps aux 2>/dev/null \
                | grep -E "pbmm2|minimap2|bwa-mem2|gatk|bcftools|sniffles|pbsv|miniwdl|freebayes|mosdepth|NanoStat" \
                | grep -v grep | awk '{print $2}'); do
                _cwd=$(readlink -f "/proc/${_pid}/cwd" 2>/dev/null) || continue
                _logfile="${_cwd}/.command.log"
                [[ -f "${_logfile}" ]] || _logfile="${_cwd}/.command.out"
                [[ -f "${_logfile}" ]] || continue
                _mtime=$(stat -c %Y "${_logfile}" 2>/dev/null) || continue
                _age=$(( _now - _mtime ))
                if (( _age > STALL_THRESHOLD )); then
                    _hrs=$(( _age / 3600 ))
                    echo -e "  ${RED}[STALL?]${NC} PID ${_pid} — no log output for ${_hrs}h in ${_cwd}"
                    echo -e "           Check: tail -f ${_cwd}/.command.log — consider killing if truly hung."
                fi
            done

            echo -e "${CYAN}──────────────────────────────────────────────────${NC}"
            sleep 120
        done
    ) &
    WATCHER_PID=$!
    trap 'kill "${WATCHER_PID}" 2>/dev/null || true' EXIT INT TERM HUP
    info "Progress monitor started (updates every 2 min)"
}

# ── Auto-wrap in tmux so a dropped connection can't kill a multi-hour run ────
# Launches DETACHED rather than exec'ing into a foreground `tmux new-session`:
# foreground attach requires a real controlling TTY ("open terminal failed: not
# a terminal" if that's ever unavailable) and, on any hiccup, wipes the pane's
# alternate-screen buffer so the real error is never seen — exactly what made
# the previous version fail silently with just "[exited]" printed. Detached
# launch has no TTY dependency and never touches the calling shell at all.
if [[ -z "${TMUX:-}" && -z "${STY:-}" && -z "${NO_TMUX:-}" && -t 0 ]]; then
    if command -v tmux &>/dev/null; then
        SESSION_NAME="ijn_pipeline_$(date +%Y%m%d_%H%M%S)"
        warn "Not running inside tmux/screen — launching in detached tmux session '${SESSION_NAME}' so a dropped connection can't kill this run."
        # NOTE: "$@" is already empty here — the arg-parsing loop at the top of
        # this script consumed it via `shift`. Must reconstruct from the parsed
        # state variables, not from "$@", or the re-launched instance silently
        # falls back to all defaults (wrong config, wrong outdir, wrong ref —
        # confirmed the hard way on 2026-07-11: it ran against production
        # config.yml instead of the --config the user actually passed).
        _REEXEC_ARGS=(--config "${CONFIG_FILE}" --results "${RESULTS_DIR}")
        [[ -n "${PLATFORM_OVERRIDE}" ]] && _REEXEC_ARGS+=(--platform "${PLATFORM_OVERRIDE}")
        [[ "${FORCE}" == "true" ]] && _REEXEC_ARGS+=(--force)
        if [[ "${RESUME}" == "-resume" ]]; then
            _REEXEC_ARGS+=(--resume)
        elif [[ -n "${RESUME}" ]]; then
            _REEXEC_ARGS+=(--session "${RESUME#-resume }")
        fi
        _QUOTED_ARGS=""
        for _a in "${_REEXEC_ARGS[@]}"; do _QUOTED_ARGS+=$(printf '%q ' "${_a}"); done
        tmux new-session -d -s "${SESSION_NAME}" -c "$(pwd)" "bash '${PIPELINE_DIR}/run_pipeline.sh' ${_QUOTED_ARGS}"
        ok "Pipeline launched in detached tmux session '${SESSION_NAME}' — it will keep running even if this terminal disconnects."
        info "Attach to watch it live:  tmux attach -t ${SESSION_NAME}"
        info "Detach anytime with Ctrl-b d without stopping it."
        exit 0
    else
        warn "tmux not found — running unwrapped. A dropped connection WILL kill this run."
        warn "Install tmux (recommended) or wrap this command in 'screen' yourself."
    fi
fi

# ── Run Nextflow pipeline ─────────────────────────────────────────────────────
step "Launching Nextflow Pipeline"

NF_LOG="${LOG_DIR}/nextflow_${TIMESTAMP}.log"
# Override with NXF_WORK_DIR=/fast/scratch/path for HPC (put work on fast scratch,
# keep reference/ and results/ on shared/slower storage).
NF_WORK="${NXF_WORK_DIR:-${PIPELINE_DIR}/nextflow_work}"

# Count samples
if [[ -n "${SAMPLESHEET}" && -f "${SAMPLESHEET}" ]]; then
    N_SAMPLES=$(tail -n +2 "${SAMPLESHEET}" | grep -c '.' || echo "?")
elif [[ -n "${N_FILES:-}" ]]; then
    N_SAMPLES="${N_FILES}"
else
    N_SAMPLES="?"
fi

info "Samples:  ${N_SAMPLES}"
info "Work dir: ${NF_WORK}"
info "Log:      ${NF_LOG}"
echo ""
echo -e "${BOLD}Tip:${NC} Nextflow will print each process as [SUBMITTED] → [RUNNING] → [DONE]"
echo -e "     Watch the log live in another terminal: ${YELLOW}tail -f ${NF_LOG}${NC}"
echo ""

_start_progress_watcher "${RESULTS_DIR}" "${N_SAMPLES}"

NF_CMD="${_CONDA_BASE}/envs/${NEXTFLOW_ENV}/bin/nextflow run ${PIPELINE_DIR}/main.nf \
    -profile ${NF_PROFILE:-local} \
    -params-file ${CONFIG_FILE} \
    -work-dir ${NF_WORK} \
    --platform ${PLATFORM} \
    --conda_env ${_CONDA_BASE}/envs/cardio \
    --deepvariant_env ${_CONDA_BASE}/envs/deepvariant \
    -ansi-log false \
    -with-timeline ${LOG_DIR}/timeline_${TIMESTAMP}.html \
    -with-report ${LOG_DIR}/nf_report_${TIMESTAMP}.html \
    ${RESUME}"

[[ -n "${PLATFORM_OVERRIDE}" ]] && NF_CMD="${NF_CMD} --platform ${PLATFORM_OVERRIDE}"

info "Starting pipeline — ${N_SAMPLES} sample(s) — WGS takes several hours..."
echo ""

# NXF_JAVA_HOME: auto-resolved from the nf conda env; NXF_VER pins to 26.04.4
_NF_ENV_PATH="${_CONDA_BASE}/envs/${NEXTFLOW_ENV}"
_NF_JAVA_HOME="${_NF_ENV_PATH}/lib/jvm"
export NXF_VER=26.04.4
# POSIX_SPAWN avoids a known JVM/Linux zombie-reaping race under heavy child-process
# forking (vfork/fork) that throws "IllegalThreadStateException: process hasn't
# exited" and aborts the whole session — hit both PBSV_CALL and PBWDL_RUN (miniwdl
# forks a process + Docker container per WDL scatter task) on 2026-07-08/09/10.
_NXF_OPTS="-Djdk.lang.Process.launchMechanism=POSIX_SPAWN"

# ── Orphan cleanup ─────────────────────────────────────────────────────────
# A prior crash can leave docker swarm services/containers (from miniwdl's pbWDL
# backend) running independently of the aborted Nextflow session. If left behind,
# a fresh -resume re-launches the same task into the same deterministic work-dir
# and collides with the orphan. Safe to always run: only removes wdl-* swarm
# services, which are ephemeral per-task containers, never anything else.
_clean_orphan_docker_services() {
    command -v docker &>/dev/null || return 0
    local svc
    for svc in $(docker service ls --format '{{.ID}} {{.Name}}' 2>/dev/null | awk '/ wdl-/{print $1}'); do
        warn "Removing orphaned docker service from a previous crash: ${svc}"
        docker service rm "${svc}" &>/dev/null || true
    done
}

# ── Launch with auto-retry ────────────────────────────────────────────────────
# The "process hasn't exited" race is transient and unpredictable but always
# recoverable via -resume (all completed work is safely cached — confirmed
# across multiple resumes). Auto-retry absorbs it without manual intervention.
MAX_RETRIES=5
RETRY_DELAY=30
ATTEMPT=1
NF_EXIT=1

while [[ "${ATTEMPT}" -le "${MAX_RETRIES}" ]]; do
    if [[ "${ATTEMPT}" -gt 1 ]]; then
        warn "Attempt ${ATTEMPT}/${MAX_RETRIES}: auto-resuming after previous failure (exit ${NF_EXIT}) in ${RETRY_DELAY}s..."
        _clean_orphan_docker_services
        sleep "${RETRY_DELAY}"
        RESUME="-resume"
        NF_CMD="${_CONDA_BASE}/envs/${NEXTFLOW_ENV}/bin/nextflow run ${PIPELINE_DIR}/main.nf \
            -profile ${NF_PROFILE:-local} \
            -params-file ${CONFIG_FILE} \
            -work-dir ${NF_WORK} \
            --platform ${PLATFORM} \
            --conda_env ${_CONDA_BASE}/envs/cardio \
            --deepvariant_env ${_CONDA_BASE}/envs/deepvariant \
            -ansi-log false \
            -with-timeline ${LOG_DIR}/timeline_${TIMESTAMP}_attempt${ATTEMPT}.html \
            -with-report ${LOG_DIR}/nf_report_${TIMESTAMP}_attempt${ATTEMPT}.html \
            ${RESUME}"
        [[ -n "${PLATFORM_OVERRIDE}" ]] && NF_CMD="${NF_CMD} --platform ${PLATFORM_OVERRIDE}"
    fi

    conda run -n "${NEXTFLOW_ENV}" bash -c "export NXF_JAVA_HOME='${_NF_JAVA_HOME}' && export NXF_VER=26.04.4 && export NXF_OPTS='${_NXF_OPTS}' && ${NF_CMD}" 2>&1 | stdbuf -oL tee -a "${NF_LOG}"
    NF_EXIT=${PIPESTATUS[0]}

    [[ "${NF_EXIT}" -eq 0 ]] && break
    ATTEMPT=$(( ATTEMPT + 1 ))
done

# Stop the progress watcher
kill "${WATCHER_PID}" 2>/dev/null || true

echo ""
if [[ "${NF_EXIT}" -eq 0 ]]; then
    ok "Nextflow pipeline completed successfully"
else
    warn "Nextflow exited with code ${NF_EXIT} after ${MAX_RETRIES} attempts"
    echo ""
    echo "  To resume from last checkpoint:"
    echo "    bash ${0} --config ${CONFIG_FILE} --resume"
    echo ""
    echo "  Recent errors from log:"
    grep -E "^\s*(ERROR|FAILED|Error)" "${NF_LOG}" | tail -15 || true
fi

# ── Population genetics stage: ancestry PCA + polygenic risk scores ────────────
# (cardio_2 "new arrangement" — runs on the cohort VCF, feeds figures into the report)
if [[ "${NF_EXIT}" -eq 0 ]]; then
    step "Population Genetics (Ancestry PCA + PRS)"
    # NOTE: bcftools is listed first deliberately. GATK/FreeBayes/DeepVariant are all
    # restricted to gatk_intervals (the cardio/comprehensive gene panel) — fine for
    # variant calling, but ancestry PCA and PRS need genome-wide common-variant coverage,
    # which only the unrestricted bcftools joint call provides. Picking a panel-restricted
    # VCF here would silently produce a near-meaningless PCA/PRS (most PGS Catalog score
    # variants fall outside a small gene panel).
    COHORT_VCF=""
    for cand in \
        "${RESULTS_DIR}/04_variants/bcftools/cohort.bcftools.norm.vcf.gz" \
        "${RESULTS_DIR}/04_variants/deepvariant/cohort.deepvariant.joint.vcf.gz" \
        "${RESULTS_DIR}/04_variants/gatk/cohort.gatk.filtered.vcf.gz"; do
        [[ -f "${cand}" ]] && { COHORT_VCF="${cand}"; break; }
    done
    PGS_DIR=$(grep -E '^pgs_dir:' "${CONFIG_FILE}" 2>/dev/null | awk -F'"' '{print $2}')
    if [[ -n "${COHORT_VCF}" ]]; then
        conda run -n "${CARDIO_ENV}" bash "${PIPELINE_DIR}/scripts/06_popgen.sh" \
            "${COHORT_VCF}" "${RESULTS_DIR}/06_popgen" "${PGS_DIR:-}" \
            2>&1 | tee "${LOG_DIR}/popgen_${TIMESTAMP}.log" || warn "popgen stage had issues (non-fatal)"
        if [[ -f "${RESULTS_DIR}/06_popgen/pca.eigenvec" ]]; then
            conda run -n "${CARDIO_ENV}" python3 "${PIPELINE_DIR}/scripts/plot_pca.py" \
                "${RESULTS_DIR}/06_popgen/pca.eigenvec" "${RESULTS_DIR}/figures" \
                "${PIPELINE_DIR}/sample_populations.tsv" 2>&1 || true
        fi
    else
        warn "No cohort VCF found — skipping PCA/PRS (needs a joint/merged multi-sample VCF)"
    fi
fi

# ── Generate HTML + Word report ───────────────────────────────────────────────
if [[ "${NF_EXIT}" -eq 0 ]]; then
    step "Generating HTML + Word Report"
    conda run -n "${REPORT_ENV}" python3 "${PIPELINE_DIR}/scripts/05_report.py" \
        --results  "${RESULTS_DIR}" \
        --config   "${CONFIG_FILE}" \
        --cardio   "${PIPELINE_DIR}/assets/cardiac_pipeline_gene_table.tsv" \
        --outdir   "${RESULTS_DIR}/07_reports" \
        2>&1 | tee "${LOG_DIR}/report_${TIMESTAMP}.log" \
        || warn "Report generation had issues — check ${LOG_DIR}/report_${TIMESTAMP}.log"
fi

# ── Final summary ─────────────────────────────────────────────────────────────
echo ""
echo -e "${BOLD}╔══════════════════════════════════════════════════════════════════╗${NC}"
echo -e "${BOLD}║                      Pipeline Complete                           ║${NC}"
echo -e "${BOLD}╚══════════════════════════════════════════════════════════════════╝${NC}"
echo ""
echo "  Results: ${RESULTS_DIR}"
echo ""
echo "  Output folders:"
echo "    01_qc/          QC statistics and figures"
echo "    02_aligned/     Aligned BAM files"
echo "    03_coverage/    Coverage (mosdepth, flagstat)"
echo "    04_variants/    SNV/indel calls (GATK, bcftools, etc.)"
echo "    05_svs/         Structural variants (Sniffles2, pbsv)"
echo "    06_cnv/         Copy number variants"
echo "    07_reports/     R figures, supplementary tables, HTML report"
echo "    pipeline_info/  Logs, Nextflow timeline, execution report"
echo ""
find "${RESULTS_DIR}/07_reports" -name "*.html" 2>/dev/null \
    | while read f; do echo "    HTML report:  $f"; done
find "${RESULTS_DIR}/07_reports" -name "*.xlsx" 2>/dev/null \
    | while read f; do echo "    Supp tables:  $f"; done
echo ""
echo "  Watch the timeline: xdg-open ${LOG_DIR}/timeline_${TIMESTAMP}.html"
echo "  Resume a failed run: bash ${0} --config ${CONFIG_FILE} --resume"
echo ""
