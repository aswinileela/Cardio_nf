#!/usr/bin/env bash
# =============================================================================
# download_databases.sh — cardio_full pipeline: download reference + databases
# =============================================================================
# Downloads into reference/ (relative to the pipeline root):
#   ESSENTIAL (always):
#     • GRCh38 no-alt reference genome + .fai + .dict + pbmm2/minimap2 index
#     • ClinVar VCF (GRCh38) + index
#     • snpEff GRCh38.99 database
#   OPTIONAL (large — enable with flags):
#     • --gatk-bundle  GATK resource bundle (dbSNP/Mills/1000G/HapMap) ~30 GB  [needed for Illumina BQSR]
#     • --gnomad       gnomAD v4.1 exomes, all chromosomes, merged ~200 GB    [ancestry-specific AF for
#                       ACMG + the report's Population Genetics section, incl. Middle Eastern/mid]
#     • --vep          Ensembl VEP GRCh38 cache ~23 GB                         [optional, run_vep — see
#                       README.md for why this is off by default even once downloaded]
#
# NOT downloaded here — already bundled: 5 example PGS Catalog scores (CAD/LDL/T2D/
# BMI/hypertension) live in pgs_scores/ for the polygenic risk score (PRS) feature.
# Point pgs_dir at a different folder in config.yml to use your own trait scores
# instead (download GRCh38-harmonised files from https://www.pgscatalog.org).
#
# Usage:
#   bash download_databases.sh                       # essential only
#   bash download_databases.sh --gatk-bundle         # + GATK bundle (Illumina)
#   bash download_databases.sh --gnomad --gatk-bundle
#   REF_ONLY=1 bash download_databases.sh            # only reference genome
# =============================================================================
set -euo pipefail

PIPELINE_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${PIPELINE_HOME}"

GREEN='\033[0;32m'; YELLOW='\033[1;33m'; RED='\033[0;31m'; CYAN='\033[0;36m'; NC='\033[0m'
info() { echo -e "${CYAN}[db]${NC} $*"; }
ok()   { echo -e "${GREEN}[ok]${NC} $*"; }
warn() { echo -e "${YELLOW}[warn]${NC} $*"; }
die()  { echo -e "${RED}[fail]${NC} $*" >&2; exit 1; }

GET_GATK=0; GET_GNOMAD=0; GET_VEP=0
for a in "$@"; do case "$a" in
    --gatk-bundle) GET_GATK=1 ;;
    --gnomad)      GET_GNOMAD=1 ;;
    --vep)         GET_VEP=1 ;;
    *) die "Unknown flag: $a" ;;
esac; done

REF_DIR="${PIPELINE_HOME}/reference/GRCh38.p14"
CLINVAR_DIR="${PIPELINE_HOME}/reference/clinvar"
GNOMAD_DIR="${PIPELINE_HOME}/reference/gnomad"
VEP_DIR="${PIPELINE_HOME}/reference/vep_cache"
mkdir -p "${REF_DIR}" "${CLINVAR_DIR}"

# Locate conda so we can use the 'cardio' env tools (samtools, gatk, pbmm2, snpEff)
for c in "${HOME}/miniforge3" "${HOME}/mambaforge" "${HOME}/anaconda3" "${HOME}/miniconda3" "/opt/miniforge3" "/opt/conda"; do
    [[ -f "${c}/etc/profile.d/conda.sh" ]] && { source "${c}/etc/profile.d/conda.sh"; break; }
done
command -v conda &>/dev/null || die "conda not found — run setup.sh first"
CR="conda run -n cardio"

dl() {  # dl <url> <output> — resumable, verified-non-empty
    local url="$1" out="$2"
    [[ -s "$out" ]] && { ok "exists: $(basename "$out")"; return; }
    info "downloading $(basename "$out") ..."
    curl -fL --retry 5 --retry-delay 10 -C - -o "$out" "$url" || die "download failed: $url"
}

# ── 1. Reference genome (GRCh38 no-alt analysis set) ─────────────────────────
REF_FA="${REF_DIR}/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
if [[ ! -s "${REF_FA}" ]]; then
    dl "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz" "${REF_FA}.gz"
    info "decompressing reference ..."; gunzip -f "${REF_FA}.gz"
fi
ok "reference genome ready"

info "indexing reference (faidx, dict, pbmm2/minimap2 mmi) ..."
[[ -s "${REF_FA}.fai" ]] || ${CR} samtools faidx "${REF_FA}"
[[ -s "${REF_DIR}/$(basename "${REF_FA}" .fna).dict" ]] || \
    ${CR} gatk CreateSequenceDictionary -R "${REF_FA}" -O "${REF_DIR}/$(basename "${REF_FA}" .fna).dict" 2>/dev/null || \
    warn "gatk dict creation failed (only needed for GATK/DeepVariant) — create later with: gatk CreateSequenceDictionary -R <ref>"
[[ -s "${REF_FA}.mmi" ]] || ${CR} pbmm2 index "${REF_FA}" "${REF_FA}.mmi" 2>/dev/null || \
    warn "pbmm2 index failed (PacBio only) — create later with: pbmm2 index <ref> <ref>.mmi"
ok "reference indexed"

# Tandem-repeats BED (PacBio only — pbsv/pbmm2 tandem-repeat-aware realignment).
# Optional/gracefully skipped if absent, but small (~7 MB) so it's fetched by default.
dl "https://github.com/PacificBiosciences/pbsv/raw/master/annotations/human_GRCh38_no_alt_analysis_set.trf.bed" \
   "${REF_DIR}/human_GRCh38_no_alt_analysis_set.trf.bed"
ok "tandem-repeats BED ready (set tandem_repeats_bed in config.yml to use it)"

[[ "${REF_ONLY:-0}" == "1" ]] && { ok "REF_ONLY set — done."; exit 0; }

# ── 2. ClinVar (GRCh38) ──────────────────────────────────────────────────────
dl "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"     "${CLINVAR_DIR}/clinvar.vcf.gz"
dl "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi" "${CLINVAR_DIR}/clinvar.vcf.gz.tbi"
ok "ClinVar ready"

# ── 3. snpEff GRCh38.99 database ──────────────────────────────────────────────
if [[ -f tools/snpEff/snpEff.jar ]]; then
    info "downloading snpEff GRCh38.99 database ..."
    ${CR} java -jar tools/snpEff/snpEff.jar download -c tools/snpEff/snpEff.config GRCh38.99 \
        || warn "snpEff DB download failed — retry: java -jar tools/snpEff/snpEff.jar download GRCh38.99"
    ok "snpEff GRCh38.99 ready"
else
    warn "tools/snpEff/snpEff.jar not found — run setup.sh first"
fi

# ── 4. OPTIONAL: GATK resource bundle (Illumina BQSR) ────────────────────────
if [[ "${GET_GATK}" -eq 1 ]]; then
    GATK_DIR="${REF_DIR}/gatk_bundle"; mkdir -p "${GATK_DIR}"
    B="https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0"
    for f in Homo_sapiens_assembly38.dbsnp138.vcf.gz Homo_sapiens_assembly38.dbsnp138.vcf.gz.tbi \
             Mills_and_1000G_gold_standard.indels.hg38.vcf.gz Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi \
             1000G_phase1.snps.high_confidence.hg38.vcf.gz 1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi \
             hapmap_3.3.hg38.vcf.gz hapmap_3.3.hg38.vcf.gz.tbi; do
        dl "${B}/${f}" "${GATK_DIR}/${f}"
    done
    ok "GATK bundle ready"
fi

# ── 5. OPTIONAL: gnomAD v4.1 exomes (population AF, ~200 GB) ──────────────────
if [[ "${GET_GNOMAD}" -eq 1 ]]; then
    mkdir -p "${GNOMAD_DIR}"
    BASE="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes"
    warn "gnomAD is ~200 GB across 24 chromosomes — this takes many hours."
    CHR_LIST=""
    for i in $(seq 1 22) X Y; do CHR_LIST="${CHR_LIST} chr${i}"; done
    LIST="${GNOMAD_DIR}/concat_list.txt"; : > "${LIST}"
    for CHR in ${CHR_LIST}; do
        VCF="gnomad.exomes.v4.1.sites.${CHR}.vcf.bgz"
        EXP=$(curl -sI "${BASE}/${VCF}" | grep -i '^content-length:' | tr -d '\r' | awk '{print $2}')
        if [[ -s "${GNOMAD_DIR}/${VCF}" && "$(stat -c%s "${GNOMAD_DIR}/${VCF}")" == "${EXP}" ]]; then
            ok "gnomAD ${CHR} already complete"; echo "${GNOMAD_DIR}/${VCF}" >> "${LIST}"; continue
        fi
        info "gnomAD ${CHR} (expect ${EXP} bytes) ..."
        curl -fL --retry 5 --retry-delay 10 -o "${GNOMAD_DIR}/${VCF}.tbi" "${BASE}/${VCF}.tbi"
        curl -fL --retry 5 --retry-delay 10 -C - -o "${GNOMAD_DIR}/${VCF}"    "${BASE}/${VCF}"
        [[ "$(stat -c%s "${GNOMAD_DIR}/${VCF}")" == "${EXP}" ]] || die "gnomAD ${CHR} size mismatch"
        echo "${GNOMAD_DIR}/${VCF}" >> "${LIST}"
    done
    info "merging 24 chromosomes into one indexed VCF (bcftools concat) ..."
    MERGED="${GNOMAD_DIR}/gnomad.exomes.v4.1.merged.vcf.gz"
    ${CR} bcftools concat --naive -f "${LIST}" -o "${MERGED}" && ${CR} bcftools index --tbi "${MERGED}"
    ok "gnomAD merged: ${MERGED}"
    echo -e "${YELLOW}  → set in config.yml:${NC} gnomad_exome_vcf: \"reference/gnomad/gnomad.exomes.v4.1.merged.vcf.gz\""
fi

# ── 6. OPTIONAL: Ensembl VEP GRCh38 cache (~23 GB) ───────────────────────────
if [[ "${GET_VEP}" -eq 1 ]]; then
    mkdir -p "${VEP_DIR}"
    dl "https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh38.tar.gz" "${VEP_DIR}/homo_sapiens_vep_115_GRCh38.tar.gz"
    info "extracting VEP cache ..."; tar -xzf "${VEP_DIR}/homo_sapiens_vep_115_GRCh38.tar.gz" -C "${VEP_DIR}"
    ok "VEP cache ready at ${VEP_DIR}"
    warn "VEP is OFF by default. Enabling run_vep requires a CSQ-parser in acmg_classify.py — leave run_vep: false unless you have added that."
fi

echo ""
ok "DATABASE DOWNLOAD COMPLETE."
echo -e "  Reference: reference/GRCh38.p14/   ClinVar: reference/clinvar/"
[[ "${GET_GNOMAD}" -eq 1 ]] && echo -e "  gnomAD:    reference/gnomad/gnomad.exomes.v4.1.merged.vcf.gz (set gnomad_exome_vcf in config.yml)"
echo -e "  Next: edit config.yml (platform, project info), put data in data/, then: ${CYAN}bash run_pipeline.sh${NC}"
