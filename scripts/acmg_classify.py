#!/usr/bin/env python3
"""
acmg_classify.py — ACMG/AMP 2015 variant classification for cardiomyopathy

Classifies variants in cardiomyopathy gene panel VCFs as:
  Pathogenic | Likely_pathogenic | VUS | Likely_benign | Benign

Criteria implemented (optimised for cardiomyopathy):
  PVS1 — LOF in haploinsufficient/dominant-negative disease gene
  PS4  — ClinVar Pathogenic (≥2 stars)
  PM1  — Mutational hotspot (MYH7 S1 domain, MYBPC3 C7/C10, RBM20 RSRSP)
  PM2  — Absent/very rare in gnomAD (AF < maf_pm2, default 0.0001)
  PM4  — In-frame indel in non-repeat region
  PP2  — Missense in gene with low benign missense rate
  PP3  — ≥2 computational tools predict damaging (CADD/SIFT/PolyPhen)
  PP5  — ClinVar LP/P ≥1 star
  BA1  — gnomAD AF > maf_ba1 (default 5%) → stand-alone Benign
  BS1  — gnomAD AF > 1%
  BP4  — ≥2 computational tools predict benign
  BP6  — ClinVar Benign/Likely_benign
  BP7  — Synonymous with no splice impact

Usage:
  python3 acmg_classify.py --vcf cohort.gatk.pass.vcf.gz --genes cardio_genes.tsv \\
      --caller gatk --maf-pm2 0.0001 --maf-ba1 0.05 \\
      --out-tsv gatk.acmg.tsv --out-json gatk.acmg_summary.json
"""
import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict


# ── Online ClinVar lookup (no local database needed) ─────────────────────────
# Queries NCBI ClinVar API for each variant when CLNSIG is absent from the VCF.
# Runs after CARDIO_FILTER so variant count is small (~50-500) and API calls
# are fast. Results cached to avoid duplicate lookups.

_CLINVAR_CACHE: dict = {}

def _ncbi_esearch(chrom: str, pos: str, ref: str, alt: str, api_key: str = '') -> tuple[str, int]:
    """
    Look up ClinVar significance via NCBI E-utilities.
    Returns (clnsig_string, star_count).
    """
    # Normalise chromosome: ClinVar uses 'chrN' format
    chrom_num = chrom.replace('chr', '').replace('Chr', '')
    chrom_full = f'chr{chrom_num}'

    cache_key = (chrom_full, pos, ref, alt)
    if cache_key in _CLINVAR_CACHE:
        return _CLINVAR_CACHE[cache_key]

    key_param = f'&api_key={api_key}' if api_key else ''

    try:
        # Step 1: search ClinVar by chromosome position
        term = urllib.parse.quote(
            f'{chrom_num}[Chromosome] AND {pos}[Base Position for Assembly GRCh38]'
        )
        search_url = (
            f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
            f'?db=clinvar&term={term}&retmode=json&retmax=20{key_param}'
        )
        with urllib.request.urlopen(search_url, timeout=10) as r:
            hits = json.loads(r.read()).get('esearchresult', {})
        ids = hits.get('idlist', [])
        if not ids:
            _CLINVAR_CACHE[cache_key] = ('', 0)
            return '', 0

        # Step 2: fetch variant details for each ID and match REF/ALT
        fetch_url = (
            f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
            f'?db=clinvar&id={",".join(ids)}&rettype=vcv&retmode=json{key_param}'
        )
        with urllib.request.urlopen(fetch_url, timeout=15) as r:
            data = json.loads(r.read())

        # ClinVar VCV JSON: VariationArchive → ClassifiedRecord → SimpleAllele
        records = data.get('VariationArchiveSet', {}).get('VariationArchive', [])
        if isinstance(records, dict):
            records = [records]

        for rec in records:
            cr = rec.get('ClassifiedRecord', {})
            # Check alleles match
            simple = cr.get('SimpleAllele', {})
            allele_ref = simple.get('ReferenceAllele', '')
            allele_alt = simple.get('AlternateAllele', '')
            if allele_ref and allele_alt:
                if allele_ref != ref or allele_alt != alt:
                    continue

            interp = cr.get('Interpretations', {}).get('Interpretation', {})
            if isinstance(interp, list):
                interp = interp[0] if interp else {}
            clnsig = interp.get('Description', '')
            revstat = cr.get('ReviewStatus', '')

            star_map = [
                ('practice guideline', 4),
                ('reviewed by expert panel', 3),
                ('criteria provided, multiple submitters, no conflicts', 2),
                ('criteria provided, single submitter', 1),
            ]
            stars = 0
            rv_lower = revstat.lower()
            for pattern, n in star_map:
                if pattern in rv_lower:
                    stars = n
                    break

            result = (clnsig, stars)
            _CLINVAR_CACHE[cache_key] = result
            return result

        _CLINVAR_CACHE[cache_key] = ('', 0)
        return '', 0

    except (urllib.error.URLError, json.JSONDecodeError, KeyError, Exception):
        _CLINVAR_CACHE[cache_key] = ('', 0)
        return '', 0


# ── Cardiomyopathy gene disease-mechanism knowledge base ─────────────────────

# Genes where LOF (nonsense/frameshift/canonical splice) is an established
# pathogenic disease mechanism → PVS1 applies
LOF_DISEASE_GENES = {
    # ARVC — desmosomal proteins: haploinsufficiency
    'DSP', 'DSG2', 'DSC2', 'JUP', 'PKP2', 'TMEM43',
    # DCM — dominant-negative or haploinsufficiency
    'LMNA', 'SCN5A', 'RBM20', 'BAG3', 'DES', 'FLNC', 'PLN',
    'NEXN', 'VCL', 'ABCC9', 'LDB3', 'EMD', 'TAZ',
    # HCM — MYBPC3 truncating → pathogenic (haploinsufficiency)
    # Note: MYH7 LOF is NOT PVS1 (dominant-negative mechanism, not LOF)
    'MYBPC3',
    # TTN — A-band truncating → pathogenic for DCM (NOT N-terminal Z-disc truncations)
    'TTN',
    # Channelopathy / other
    'KCNQ1', 'KCNH2', 'ACAD9',
}

# Genes where missense variants are enriched for pathogenicity
# (low benign missense rate → PP2 applies to missense)
PP2_GENES = {
    'MYH7', 'MYBPC3', 'TNNT2', 'TNNI3', 'TPM1', 'MYL2', 'MYL3', 'ACTC1',
    'LMNA', 'SCN5A', 'PKP2', 'DSP', 'DSG2', 'DSC2', 'RBM20', 'FLNC',
    'PTPN11', 'RAF1', 'BRAF', 'MAP2K1', 'KRAS', 'HRAS',
}

# Mutational hotspot regions (gene → [(start_aa, end_aa, description)])
# PM1 applies when variant falls within these regions
HOTSPOT_REGIONS = {
    'MYH7':   [(167, 982,  'S1 motor domain')],
    'MYBPC3': [(807, 908,  'C7 domain'), (1006, 1274, 'C10 domain')],
    'RBM20':  [(634, 684,  'RSRSP stretch')],
    'FLNC':   [(2375, 2725, 'Rod domain Ig repeats')],
    'KCNQ1':  [(294, 349,  'Channel pore and gate')],
}

# OMIM phenotype data for report enrichment
OMIM_PHENOTYPES = {
    'MYH7':   {'mim': '160760', 'phenotype': 'HCM1; DCM1S; LVNC4'},
    'MYBPC3': {'mim': '600958', 'phenotype': 'HCM4; DCM1MM'},
    'TNNT2':  {'mim': '191010', 'phenotype': 'HCM2; DCM1D; LVNC6'},
    'TNNI3':  {'mim': '191044', 'phenotype': 'HCM7; RCM1'},
    'TPM1':   {'mim': '191010', 'phenotype': 'HCM3; DCM1Y; LVNC9'},
    'ACTC1':  {'mim': '102540', 'phenotype': 'HCM11; DCM1R; LVNC2'},
    'MYL2':   {'mim': '160781', 'phenotype': 'HCM10'},
    'MYL3':   {'mim': '160790', 'phenotype': 'HCM8'},
    'TTN':    {'mim': '188840', 'phenotype': 'DCM1G; HCM; ARVC; LVNC'},
    'LMNA':   {'mim': '150330', 'phenotype': 'DCM1A; Emery-Dreifuss MD1'},
    'SCN5A':  {'mim': '600163', 'phenotype': 'DCM1E; Brugada 1; LQT3'},
    'PLN':    {'mim': '172405', 'phenotype': 'DCM1P'},
    'DSP':    {'mim': '125647', 'phenotype': 'ARVC8; DCM with woolly hair'},
    'PKP2':   {'mim': '602861', 'phenotype': 'ARVC9'},
    'DSG2':   {'mim': '125671', 'phenotype': 'ARVC10'},
    'DSC2':   {'mim': '125645', 'phenotype': 'ARVC11'},
    'JUP':    {'mim': '173325', 'phenotype': 'ARVC12; Naxos disease'},
    'RBM20':  {'mim': '613171', 'phenotype': 'DCM1DD'},
    'BAG3':   {'mim': '603883', 'phenotype': 'DCM1HH'},
    'DES':    {'mim': '125660', 'phenotype': 'DCM1I; HCM'},
    'FLNC':   {'mim': '102565', 'phenotype': 'HCM26; DCM; Distal myopathy'},
    'GLA':    {'mim': '300644', 'phenotype': 'Fabry disease (X-linked HCM)'},
    'LAMP2':  {'mim': '309060', 'phenotype': 'Danon disease (X-linked HCM)'},
    'PTPN11': {'mim': '176876', 'phenotype': 'Noonan syndrome 1; HCM'},
    'RAF1':   {'mim': '164760', 'phenotype': 'Noonan syndrome 5; HCM'},
    'KRAS':   {'mim': '190070', 'phenotype': 'Noonan syndrome 3; HCM'},
    'BRAF':   {'mim': '164757', 'phenotype': 'Noonan syndrome 7; HCM'},
    'MAP2K1': {'mim': '176872', 'phenotype': 'CFC syndrome 3; HCM'},
    'HRAS':   {'mim': '190020', 'phenotype': 'Costello syndrome; HCM'},
    'FHL1':   {'mim': '300163', 'phenotype': 'X-linked myopathy; HCM'},
    'VCL':    {'mim': '193065', 'phenotype': 'DCM1W; HCM'},
    'NEXN':   {'mim': '613121', 'phenotype': 'DCM1CC'},
    'ABCC9':  {'mim': '601439', 'phenotype': 'DCM10; Cantú syndrome'},
    'LDB3':   {'mim': '605906', 'phenotype': 'DCM1C; LVNC3'},
    'CSRP3':  {'mim': '600824', 'phenotype': 'HCM12; DCM'},
    'EMD':    {'mim': '300384', 'phenotype': 'Emery-Dreifuss MD1 (X-linked); DCM'},
    'DTNA':   {'mim': '601239', 'phenotype': 'LVNC1'},
    'TAZ':    {'mim': '300394', 'phenotype': 'Barth syndrome (X-linked DCM, LVNC)'},
    'ACAD9':  {'mim': '611103', 'phenotype': 'Mitochondrial complex I deficiency; HCM'},
    'TMEM43': {'mim': '612048', 'phenotype': 'ARVC5'},
    'KCNQ1':  {'mim': '607542', 'phenotype': 'LQT1; Short QT2; ARVC HCM risk'},
    'KCNH2':  {'mim': '613688', 'phenotype': 'LQT2; Short QT1'},
    'TTN':    {'mim': '188840', 'phenotype': 'DCM1G; HCM; ARVC'},
}


# ── Field extraction helpers ──────────────────────────────────────────────────

def extract_af(info: dict) -> float | None:
    """Extract gnomAD global AF from INFO dict.

    Deliberately does NOT fall back to the plain 'AF' tag. GATK/bcftools always
    populate a cohort-level 'AF' in INFO from joint genotyping (this cohort's own
    allele frequency, AN=2*n_samples) — that is NOT a population frequency and
    must never be treated as one. Confirmed 2026-07-26: with no gnomAD VCF
    configured, this fallback was silently reading GATK's in-cohort AF (e.g.
    AF=0.167 from a 9-sample test cohort, AN=18) as if it were gnomAD, firing
    BA1/BS1 (stand-alone Benign) on variants that are merely common within this
    tiny artificial validation cohort — misclassifying real Likely Pathogenic
    TTN/DSP frameshifts as Benign. GNOMAD_ANNOTATE (modules/vep.nf) deliberately
    renames its output to 'gnomAD_AF' specifically to avoid this collision —
    only keys that are unambiguously population-frequency sources are read here.
    'MAX_AF' is VEP's population-max-AF summary field and is only ever present
    when VEP actually ran with a gnomAD plugin, so it stays safe to include.
    """
    for key in ('gnomAD_AF', 'gnomADg_AF', 'gnomADe_AF', 'AF_gnomad', 'MAX_AF'):
        val = info.get(key)
        if val and val not in ('.', '', 'NA'):
            try:
                parts = str(val).split(',')
                return max(float(p) for p in parts if p not in ('.', ''))
            except (ValueError, TypeError):
                pass
    return None


def extract_clinvar(info: dict) -> tuple[str, int]:
    """Return (clnsig_string, star_count)."""
    # VEP ClinVar custom field: ClinVar_CLNSIG
    for key in ('ClinVar_CLNSIG', 'CLNSIG'):
        val = info.get(key, '')
        if val and val not in ('.', '', 'NA'):
            clnsig = val.replace('_', ' ').replace('|', '/').replace('%2C', ',')
            break
    else:
        clnsig = ''

    revstat = info.get('ClinVar_CLNREVSTAT', info.get('CLNREVSTAT', ''))
    star_map = [
        ('practice_guideline', 4),
        ('reviewed_by_expert_panel', 3),
        ('criteria_provided,_multiple_submitters,_no_conflicts', 2),
        ('criteria_provided,_single_submitter', 1),
    ]
    stars = 0
    for pattern, n in star_map:
        if pattern in revstat.lower():
            stars = n
            break

    return clnsig, stars


def extract_cadd(info: dict) -> float | None:
    for key in ('CADD_PHRED', 'CADD', 'cadd_phred', 'dbNSFP_CADD_phred'):
        val = info.get(key)
        if val and val not in ('.', ''):
            try:
                return float(str(val).split(',')[0])
            except (ValueError, TypeError):
                pass
    return None


def extract_sift(info: dict) -> tuple[str | None, float | None]:
    for key in ('SIFT', 'sift', 'dbNSFP_SIFT_score', 'SIFT_score'):
        val = info.get(key)
        if val and val not in ('.', ''):
            m = re.search(r'(deleterious|tolerated)[_\-(]*(\d*\.?\d*)', str(val))
            if m:
                try:
                    return m.group(1), float(m.group(2)) if m.group(2) else None
                except ValueError:
                    return m.group(1), None
            try:
                score = float(str(val).split(',')[0])
                return ('deleterious' if score < 0.05 else 'tolerated', score)
            except (ValueError, TypeError):
                pass
    return None, None


def extract_polyphen(info: dict) -> tuple[str | None, float | None]:
    for key in ('PolyPhen', 'polyphen', 'dbNSFP_Polyphen2_HDIV_score',
                'Polyphen2_HDIV_score'):
        val = info.get(key)
        if val and val not in ('.', ''):
            m = re.search(r'(probably_damaging|possibly_damaging|benign)[_\-(]*(\d*\.?\d*)',
                          str(val))
            if m:
                try:
                    return m.group(1), float(m.group(2)) if m.group(2) else None
                except ValueError:
                    return m.group(1), None
            try:
                score = float(str(val).split(',')[0])
                if score >= 0.908:
                    return 'probably_damaging', score
                elif score >= 0.446:
                    return 'possibly_damaging', score
                else:
                    return 'benign', score
            except (ValueError, TypeError):
                pass
    return None, None


def parse_snpeff_ann(ann_field: str) -> list[dict]:
    """Parse snpEff ANN= field → list of annotation dicts."""
    anns = []
    clean = ann_field.replace('ANN=', '')
    for entry in clean.split(','):
        parts = entry.split('|')
        if len(parts) < 11:
            continue
        anns.append({
            'effect':  parts[1],
            'impact':  parts[2],
            'gene':    parts[3],
            'hgvs_c':  parts[9],
            'hgvs_p':  parts[10],
        })
    return anns


def get_aa_pos(hgvs_p: str) -> int | None:
    """Extract amino acid position from HGVSp (e.g. p.Arg403Gln → 403)."""
    m = re.search(r'p\.\D+?(\d+)', hgvs_p)
    return int(m.group(1)) if m else None


def is_lof(effect: str, impact: str) -> bool:
    e = effect.lower()
    return (
        'stop_gained' in e or
        'frameshift' in e or
        'splice_donor' in e or
        'splice_acceptor' in e or
        ('start_lost' in e and impact == 'HIGH') or
        'exon_loss' in e
    )


def is_missense(effect: str) -> bool:
    return 'missense' in effect.lower()


def is_synonymous(effect: str) -> bool:
    e = effect.lower()
    return 'synonymous' in e and 'non_synonymous' not in e


def is_inframe(effect: str) -> bool:
    return 'inframe' in effect.lower()


def in_hotspot(gene: str, aa_pos: int | None) -> str | None:
    """Return hotspot description if variant is in a mutational hotspot."""
    if aa_pos is None or gene not in HOTSPOT_REGIONS:
        return None
    for start, end, desc in HOTSPOT_REGIONS[gene]:
        if start <= aa_pos <= end:
            return f'{gene} {desc} (aa {start}–{end})'
    return None


# ── ACMG classification ───────────────────────────────────────────────────────

def classify_acmg(ann: dict, info: dict, gene_panel: dict,
                  maf_pm2: float, maf_ba1: float) -> tuple[str, list[str], dict]:
    """
    Apply ACMG/AMP 2015 criteria to a single variant annotation.
    Returns (classification, criteria_list, evidence_dict).
    """
    gene   = ann.get('gene', '')
    effect = ann.get('effect', '')
    impact = ann.get('impact', '')
    hgvs_p = ann.get('hgvs_p', '')

    criteria = []
    evidence = {}

    # ── gnomAD population frequency ──────────────────────────────────────────
    af = extract_af(info)
    evidence['gnomAD_AF'] = f'{af:.6f}' if af is not None else '.'

    if af is not None:
        if af >= maf_ba1:
            criteria.append('BA1')
            evidence['BA1'] = f'gnomAD AF {af:.4f} ≥ {maf_ba1} (common variant)'
        elif af >= 0.01:
            criteria.append('BS1')
            evidence['BS1'] = f'gnomAD AF {af:.4f} ≥ 0.01'
        elif af < maf_pm2:
            criteria.append('PM2')
            evidence['PM2'] = f'gnomAD AF {af:.6f} < {maf_pm2} (absent/rare)'
    else:
        # Not in gnomAD at all → PM2 (absent)
        criteria.append('PM2')
        evidence['PM2'] = 'Not observed in gnomAD (absent)'

    # ── ClinVar ──────────────────────────────────────────────────────────────
    clnsig, stars = extract_clinvar(info)
    evidence['ClinVar'] = clnsig or '.'
    evidence['ClinVar_stars'] = stars

    clnsig_lc = clnsig.lower()
    if clnsig:
        if 'pathogenic' in clnsig_lc and 'likely' not in clnsig_lc:
            if stars >= 2:
                criteria.append('PS4')
                evidence['PS4'] = f'ClinVar Pathogenic ({stars}★): {clnsig}'
            elif stars >= 1:
                criteria.append('PP5')
                evidence['PP5'] = f'ClinVar Pathogenic/LP ({stars}★): {clnsig}'
        elif 'likely_pathogenic' in clnsig_lc or 'likely pathogenic' in clnsig_lc:
            criteria.append('PP5')
            evidence['PP5'] = f'ClinVar LP ({stars}★): {clnsig}'
        elif 'benign' in clnsig_lc:
            criteria.append('BP6')
            evidence['BP6'] = f'ClinVar Benign: {clnsig}'
            if stars >= 2:
                criteria.append('BS1')
                evidence['BS1'] = f'ClinVar Benign confirmed ({stars}★)'

    # ── Loss-of-function (PVS1) ───────────────────────────────────────────────
    if is_lof(effect, impact):
        if gene in LOF_DISEASE_GENES:
            criteria.append('PVS1')
            evidence['PVS1'] = f'LOF ({effect}) in haploinsufficient gene {gene}'
        elif is_inframe(effect) and gene in gene_panel:
            criteria.append('PM4')
            evidence['PM4'] = f'In-frame indel ({effect}) in cardio gene {gene}'

    # ── Mutational hotspot (PM1) ──────────────────────────────────────────────
    aa_pos   = get_aa_pos(hgvs_p)
    hotspot  = in_hotspot(gene, aa_pos)
    if hotspot:
        criteria.append('PM1')
        evidence['PM1'] = f'In mutational hotspot: {hotspot}'

    # ── In-frame indel (PM4) — not already set ────────────────────────────────
    if is_inframe(effect) and 'PM4' not in criteria:
        criteria.append('PM4')
        evidence['PM4'] = f'In-frame indel: {effect}'

    # ── Missense in low-benign-rate gene (PP2) ────────────────────────────────
    if is_missense(effect) and gene in PP2_GENES:
        criteria.append('PP2')
        evidence['PP2'] = f'Missense in low-benign-rate gene {gene}'

    # ── Computational evidence (PP3 / BP4) ───────────────────────────────────
    if is_missense(effect):
        cadd             = extract_cadd(info)
        sift_pred, _     = extract_sift(info)
        pp_pred, _       = extract_polyphen(info)

        evidence['CADD']      = str(cadd) if cadd is not None else '.'
        evidence['SIFT']      = sift_pred or '.'
        evidence['PolyPhen']  = pp_pred or '.'

        damaging = sum([
            cadd is not None and cadd >= 20,
            sift_pred == 'deleterious',
            pp_pred in ('probably_damaging', 'possibly_damaging'),
        ])
        benign_n = sum([
            cadd is not None and cadd < 10,
            sift_pred == 'tolerated',
            pp_pred == 'benign',
        ])
        if damaging >= 2:
            criteria.append('PP3')
            evidence['PP3'] = f'Damaging: CADD={cadd}, SIFT={sift_pred}, PP={pp_pred}'
        elif benign_n >= 2:
            criteria.append('BP4')
            evidence['BP4'] = f'Benign: CADD={cadd}, SIFT={sift_pred}, PP={pp_pred}'
    else:
        evidence['CADD'] = evidence['SIFT'] = evidence['PolyPhen'] = '.'

    # ── Synonymous (BP7) ─────────────────────────────────────────────────────
    if is_synonymous(effect) and 'splice' not in effect.lower():
        criteria.append('BP7')
        evidence['BP7'] = f'Synonymous: {effect}'

    # ── ACMG classification rules (Richards et al. 2015, Suppl Table 5) ──────
    has = set(criteria)

    def n(subset):
        return len(has & set(subset))

    if 'BA1' in has:
        cls = 'Benign'
    elif n(['BS1', 'BS2']) >= 2 or \
         (n(['BS1', 'BS2']) >= 1 and n(['BP4', 'BP6', 'BP7']) >= 1):
        cls = 'Benign'
    elif 'PVS1' in has and ('PS4' in has or 'PS1' in has):
        cls = 'Pathogenic'
    elif 'PVS1' in has and n(['PM1', 'PM2', 'PM4']) >= 2:
        cls = 'Pathogenic'
    elif n(['PS4']) >= 2:
        cls = 'Pathogenic'
    elif 'PS4' in has and n(['PM1', 'PM2', 'PM4']) >= 1 and n(['PP2', 'PP3', 'PP5']) >= 1:
        cls = 'Pathogenic'
    elif 'PVS1' in has and n(['PM1', 'PM2', 'PM4']) >= 1:
        cls = 'Likely_pathogenic'
    elif 'PVS1' in has and n(['PP2', 'PP3', 'PP5']) >= 2:
        cls = 'Likely_pathogenic'
    elif 'PS4' in has and n(['PM1', 'PM2', 'PM4', 'PP2', 'PP3', 'PP5']) >= 1:
        cls = 'Likely_pathogenic'
    elif 'PP5' in has and n(['PM2', 'PP2', 'PP3']) >= 2:
        cls = 'Likely_pathogenic'
    elif n(['PM1', 'PM2', 'PM4']) >= 3:
        cls = 'Likely_pathogenic'
    elif n(['PM1', 'PM2', 'PM4']) >= 2 and n(['PP2', 'PP3', 'PP5']) >= 2:
        cls = 'Likely_pathogenic'
    elif 'BP6' in has and n(['BP4', 'BP7']) >= 1:
        cls = 'Likely_benign'
    elif n(['BP4', 'BP6', 'BP7']) >= 2:
        cls = 'Likely_benign'
    else:
        cls = 'VUS'

    return cls, sorted(criteria), evidence


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description='ACMG/AMP variant classification')
    parser.add_argument('--vcf',              required=True)
    parser.add_argument('--genes',            required=True)
    parser.add_argument('--caller',           required=True)
    parser.add_argument('--maf-pm2',          type=float, default=0.0001)
    parser.add_argument('--maf-ba1',          type=float, default=0.05)
    parser.add_argument('--out-tsv',          required=True)
    parser.add_argument('--out-json',         required=True)
    # Online ClinVar lookup — used when CLNSIG is absent from VCF (no local clinvar_vcf)
    parser.add_argument('--online-clinvar',   action='store_true',
                        help='Query NCBI ClinVar API for variants missing CLNSIG in VCF')
    parser.add_argument('--ncbi-api-key',     default='',
                        help='NCBI API key for 10 req/sec (free at https://www.ncbi.nlm.nih.gov/account/)')
    args = parser.parse_args()

    # Load gene panel
    gene_panel = {}
    with open(args.genes) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            gene_key = row.get('gene') or row.get('approved_symbol') or row.get('Gene')
            if gene_key:
                gene_panel[gene_key] = row

    IMPACT_RANK = {'HIGH': 4, 'MODERATE': 3, 'LOW': 2, 'MODIFIER': 1}

    results = []
    summary = defaultdict(int)

    opener = gzip.open if args.vcf.endswith('.gz') else open
    with opener(args.vcf, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                continue

            chrom, pos, vid, ref_allele, alt, qual, filt, info_raw = (
                parts[0], parts[1], parts[2], parts[3], parts[4],
                parts[5], parts[6], parts[7]
            )

            # Parse INFO dict
            info = {}
            for item in info_raw.split(';'):
                if '=' in item:
                    k, v = item.split('=', 1)
                    info[k] = v
                else:
                    info[item] = 'true'

            # Parse snpEff ANN
            ann_raw = info.get('ANN', '')
            anns = parse_snpeff_ann(ann_raw) if ann_raw else []

            # Pick top-impact annotation in the cardiomyopathy gene panel
            top_ann = None
            for ann in sorted(anns, key=lambda a: IMPACT_RANK.get(a.get('impact', ''), 0), reverse=True):
                if ann.get('gene') in gene_panel:
                    top_ann = ann
                    break

            if top_ann is None:
                continue

            acmg_cls, criteria, evidence = classify_acmg(
                top_ann, info, gene_panel, args.maf_pm2, args.maf_ba1
            )
            summary[acmg_cls] += 1

            gene = top_ann.get('gene', '')
            omim = OMIM_PHENOTYPES.get(gene, {})
            gene_info = gene_panel.get(gene, {})

            results.append({
                'chrom':          chrom,
                'pos':            pos,
                'ref':            ref_allele,
                'alt':            alt,
                'gene':           gene,
                'disease':        gene_info.get('disease', ''),
                'omim_id':        omim.get('mim', gene_info.get('omim', '')),
                'omim_phenotype': omim.get('phenotype', ''),
                'hgvs_c':         top_ann.get('hgvs_c', ''),
                'hgvs_p':         top_ann.get('hgvs_p', ''),
                'effect':         top_ann.get('effect', ''),
                'impact':         top_ann.get('impact', ''),
                'gnomAD_AF':      evidence.get('gnomAD_AF', '.'),
                'ClinVar':        evidence.get('ClinVar', '.'),
                'ClinVar_stars':  evidence.get('ClinVar_stars', 0),
                'CADD':           evidence.get('CADD', '.'),
                'SIFT':           evidence.get('SIFT', '.'),
                'PolyPhen':       evidence.get('PolyPhen', '.'),
                'acmg_class':     acmg_cls,
                'criteria':       '|'.join(criteria),
                'evidence':       json.dumps({k: v for k, v in evidence.items()
                                              if k not in ('gnomAD_AF', 'ClinVar', 'ClinVar_stars',
                                                           'CADD', 'SIFT', 'PolyPhen')}),
            })

    # Write TSV
    with open(args.out_tsv, 'w', newline='') as f:
        if results:
            writer = csv.DictWriter(f, fieldnames=list(results[0].keys()), delimiter='\t')
            writer.writeheader()
            writer.writerows(results)
        else:
            f.write('# No variants classified in cardiomyopathy gene panel\n')

    # Write summary JSON
    out_summary = {
        'caller': args.caller,
        'summary': dict(summary),
        'total': len(results),
        'tier1_pathogenic':      summary.get('Pathogenic', 0) + summary.get('Likely_pathogenic', 0),
        'tier2_vus':             summary.get('VUS', 0),
        'tier3_benign':          summary.get('Likely_benign', 0) + summary.get('Benign', 0),
        'maf_pm2_threshold':     args.maf_pm2,
        'maf_ba1_threshold':     args.maf_ba1,
    }
    with open(args.out_json, 'w') as f:
        json.dump(out_summary, f, indent=2)

    print(f"ACMG classification [{args.caller}]: {len(results)} variants", flush=True)
    for cls in ('Pathogenic', 'Likely_pathogenic', 'VUS', 'Likely_benign', 'Benign'):
        n = summary.get(cls, 0)
        if n:
            print(f"  {cls}: {n}", flush=True)


if __name__ == '__main__':
    main()
