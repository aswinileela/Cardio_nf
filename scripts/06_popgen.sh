#!/usr/bin/env bash
# =============================================================================
# 06_popgen.sh — cardio_2 population-genetics stage (ancestry PCA + PRS)
# =============================================================================
# Runs on the cohort multi-sample VCF the pipeline already produced. Two parts:
#   • PCA        — plink2 --pca on LD-pruned common variants → per-sample PCs
#                  (population structure for a multi-ethnic cohort)
#   • PRS        — plink2 --score for each PGS Catalog score file provided
#                  (polygenic risk for cardiometabolic traits)
#
# Both are OPTIONAL and skip gracefully:
#   - if plink2 is not installed → the stage is skipped with a clear message
#   - if no PGS score files are given → PRS is skipped, PCA still runs
#
# Usage:
#   bash 06_popgen.sh <cohort.vcf.gz> <outdir> [pgs_dir]
#     cohort.vcf.gz : multi-sample joint VCF (e.g. results/04_variants/deepvariant/cohort.deepvariant.joint.vcf.gz)
#     outdir        : where to write PCA/PRS outputs (e.g. results/06_popgen)
#     pgs_dir       : optional dir of PGS Catalog scoring files (*.txt / *.txt.gz, harmonised to GRCh38)
# =============================================================================
set -uo pipefail

VCF="${1:?cohort VCF required}"
OUT="${2:?output dir required}"
PGS_DIR="${3:-}"
mkdir -p "${OUT}"

echo "[popgen] input VCF : ${VCF}"
echo "[popgen] output    : ${OUT}"

if ! command -v plink2 >/dev/null 2>&1; then
    echo "[popgen] plink2 not found — SKIPPING PCA/PRS."
    echo "[popgen] install with:  mamba install -n cardio -c bioconda plink2"
    echo "SKIPPED_NO_PLINK2" > "${OUT}/.popgen_status"
    exit 0
fi

# ── 1. Build a plink dataset: biallelic SNPs, PASS, common, LD-pruned ─────────
echo "[popgen] building LD-pruned SNP set for PCA ..."
plink2 --vcf "${VCF}" --vcf-half-call m \
       --autosome \
       --snps-only just-acgt --max-alleles 2 \
       --maf 0.05 --geno 0.1 --hwe 1e-6 \
       --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 100 \
       --make-pgen --out "${OUT}/cohort_qc" 2>&1 | tail -3

# Number of samples → choose PC count, and small-cohort overrides.
N_SAMP=$(wc -l < "${OUT}/cohort_qc.psam"); N_SAMP=$((N_SAMP - 1))
N_PC=10; [[ "${N_SAMP}" -le 10 ]] && N_PC=$((N_SAMP > 2 ? N_SAMP - 1 : 2))
SMALL=""; [[ "${N_SAMP}" -lt 50 ]] && SMALL=1   # plink2 guards PCA/LD on <50 samples
APPROX="approx"; [[ -n "${SMALL}" ]] && APPROX=""       # approx needs a large cohort
BADLD="";  [[ -n "${SMALL}" ]] && BADLD="--bad-ld"      # allow LD estimates on small n

# LD-prune (best-effort; small cohorts fall back to all QC'd variants)
plink2 --pfile "${OUT}/cohort_qc" ${BADLD} \
       --indep-pairwise 200 50 0.2 --out "${OUT}/prune" 2>&1 | tail -2 || true
EXTRACT=""; [[ -s "${OUT}/prune.prune.in" ]] && EXTRACT="--extract ${OUT}/prune.prune.in"
[[ -z "${EXTRACT}" ]] && echo "[popgen] LD-pruning unavailable/empty — PCA on all QC'd variants."

# Small cohorts: plink2 PCA needs an allele-frequency file (can't impute from <50 samples)
FREQ=""
if [[ -n "${SMALL}" ]]; then
    plink2 --pfile "${OUT}/cohort_qc" ${EXTRACT} --freq --out "${OUT}/cohort_freq" 2>&1 | tail -1
    [[ -s "${OUT}/cohort_freq.afreq" ]] && FREQ="--read-freq ${OUT}/cohort_freq.afreq"
fi

# ── 2. PCA ───────────────────────────────────────────────────────────────────
echo "[popgen] running PCA (${N_PC} PCs, ${N_SAMP} samples) ..."
plink2 --pfile "${OUT}/cohort_qc" \
       ${EXTRACT} ${FREQ} \
       --pca ${N_PC} ${APPROX} \
       --out "${OUT}/pca" 2>&1 | tail -3
if [[ -f "${OUT}/pca.eigenvec" ]]; then
    echo "[popgen] PCA done → ${OUT}/pca.eigenvec"
else
    echo "[popgen] PCA produced no output (cohort may be too small for --pca approx; try without 'approx')."
fi

# ── 3. PRS for each provided PGS Catalog score file ──────────────────────────
if [[ -n "${PGS_DIR}" && -d "${PGS_DIR}" ]]; then
    shopt -s nullglob
    SCORES=( "${PGS_DIR}"/*.txt "${PGS_DIR}"/*.txt.gz )
    if [[ ${#SCORES[@]} -eq 0 ]]; then
        echo "[popgen] no PGS score files (*.txt/*.txt.gz) in ${PGS_DIR} — skipping PRS."
    else
        # PRS needs a variant-ID scheme that will actually match the score files.
        # cohort_qc's IDs are chr:pos:ref:alt and MAF>0.05-filtered (built for PCA/LD-pruning),
        # which is both the wrong ID scheme (PGS Catalog harmonised files give position + a
        # separate effect-allele column, not a ref/alt-encoded ID) and too restrictive for PRS
        # (drops lower-frequency variants that a score may still weight). Build a dedicated
        # position-only-ID, unfiltered-biallelic-SNP dataset instead.
        echo "[popgen] building position-keyed SNP set for PRS matching ..."
        # --rm-dup exclude-all: a handful of positions carry >1 biallelic record after
        # multiallelic splitting (same POS, different ALT) — under a position-only ID
        # scheme these collide and can't be resolved from the ID alone, so drop all
        # copies at those positions rather than guess which one a score file means.
        plink2 --vcf "${VCF}" --vcf-half-call m \
               --autosome --snps-only just-acgt --max-alleles 2 \
               --set-all-var-ids '@:#' --new-id-max-allele-len 100 \
               --rm-dup exclude-all \
               --make-pgen --out "${OUT}/cohort_prs" 2>&1 | tail -3

        # Same small-cohort guard as the PCA build above: plink2 --score needs decent
        # allele frequencies and refuses to impute them from <50 samples, so a frequency
        # file must be supplied explicitly for a 9-sample cohort. In-cohort frequencies
        # are a rough stand-in (not a population reference) — the report caveat below
        # covers this.
        PRS_FREQ=""
        if [[ -n "${SMALL}" ]]; then
            plink2 --pfile "${OUT}/cohort_prs" --freq --out "${OUT}/cohort_prs_freq" 2>&1 | tail -1
            [[ -s "${OUT}/cohort_prs_freq.afreq" ]] && PRS_FREQ="--read-freq ${OUT}/cohort_prs_freq.afreq"
        fi

        : > "${OUT}/prs_summary.tsv"
        printf 'score\tn_variants_in_file\tn_variants_matched\n' > "${OUT}/prs_match_rate.tsv"
        for SC in "${SCORES[@]}"; do
            NAME="$(basename "${SC}" | sed 's/\.txt\(\.gz\)\?$//')"
            echo "[popgen] scoring PRS: ${NAME}"
            CAT="cat"; [[ "${SC}" == *.gz ]] && CAT="zcat"
            MATCHFILE="${OUT}/${NAME}.match.tsv"
            # PGS Catalog harmonised ('_hmPOS_') files: locate hm_chr/hm_pos/effect_allele/
            # effect_weight BY HEADER NAME (column order isn't guaranteed identical across
            # scores) and emit "<hm_chr>:<hm_pos>  effect_allele  effect_weight" — matching
            # the '@:#' (chr:pos, no allele; plink2's '@' is the bare chrom number/letter,
            # NOT the VCF's "chr"-prefixed name) ID scheme built above. plink2 --score then
            # determines effect-allele orientation itself from the given allele column, so
            # ref/alt representation differences between the score file and our VCF don't
            # need to match exactly. Rows with missing/unliftable hm_pos (harmonisation
            # failures, expected for a small fraction of variants) are dropped.
            "${CAT}" "${SC}" | awk -F'\t' '
                /^#/ { next }
                !seen_header {
                    seen_header = 1
                    for (i=1;i<=NF;i++) h[$i]=i
                    if (!("hm_chr" in h) || !("hm_pos" in h) || !("effect_allele" in h) || !("effect_weight" in h)) {
                        print "MISSING_EXPECTED_COLUMNS" > "/dev/stderr"; exit 1
                    }
                    next
                }
                { c=$(h["hm_chr"]); p=$(h["hm_pos"]); a=$(h["effect_allele"]); w=$(h["effect_weight"]) }
                c!="" && p!="" && p!="NA" && a!="" && w!="" {
                    key = c ":" p "\t" a
                    if (!(key in dup)) { dup[key]=1; print c ":" p "\t" a "\t" w }
                }
            ' > "${MATCHFILE}" || { echo "[popgen] PRS ${NAME} skipped — file doesn't have the expected harmonised columns (hm_chr/hm_pos/effect_allele/effect_weight)."; continue; }
            N_FILE=$(( $("${CAT}" "${SC}" | grep -vc '^#') - 1 ))
            N_MATCH=$(wc -l < "${MATCHFILE}")
            printf '%s\t%s\t%s\n' "${NAME}" "${N_FILE}" "${N_MATCH}" >> "${OUT}/prs_match_rate.tsv"
            if [[ "${N_MATCH}" -eq 0 ]]; then
                echo "[popgen] PRS ${NAME} skipped — 0 usable rows after harmonised-column extraction."
                continue
            fi
            plink2 --pfile "${OUT}/cohort_prs" ${PRS_FREQ} \
                   --score "${MATCHFILE}" 1 2 3 cols=+scoresums \
                   --out "${OUT}/prs_${NAME}" 2>&1 | tail -3 || \
                echo "[popgen] PRS ${NAME} failed — see ${OUT}/prs_${NAME}.log"
        done
        echo "[popgen] PRS outputs → ${OUT}/prs_*.sscore (match rates in prs_match_rate.tsv)"
    fi
else
    echo "[popgen] no PGS directory given — PRS skipped (PCA still produced)."
    echo "[popgen] To add PRS: download cardiometabolic scores from https://www.pgscatalog.org (GRCh38-harmonised),"
    echo "         put them in a folder, and re-run:  bash 06_popgen.sh <vcf> <outdir> <pgs_dir>"
fi

echo "OK" > "${OUT}/.popgen_status"
echo "[popgen] complete."
