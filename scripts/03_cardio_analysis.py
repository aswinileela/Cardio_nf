#!/usr/bin/env python3
"""
03_cardio_analysis.py — Cardiomyopathy variant analysis
Aggregates annotated VCF/TSV + ACMG classification + ClinVar + gnomAD data.
Classifies variants by:
  - Cardiomyopathy type (HCM, DCM, ARVC, LVNC, RCM, RASopathy)
  - Clinical tier (Tier 1: P/LP, Tier 2: VUS, Tier 3: B/LB)
  - ACMG criteria met
  - gnomAD population frequency
  - ClinVar significance with review stars
  - In-silico predictors (CADD, SIFT, PolyPhen)
  - OMIM disease-gene associations
Outputs: cardio_analysis.json
"""
import json
import csv
import sys
import re
import subprocess
from pathlib import Path
from collections import defaultdict


# snpEff impact rank (higher = more severe)
IMPACT_RANK = {'HIGH': 4, 'MODERATE': 3, 'LOW': 2, 'MODIFIER': 1}

# ACMG clinical tier mapping
ACMG_TIER = {
    'Pathogenic':        1,
    'Likely_pathogenic': 1,
    'VUS':               2,
    'Likely_benign':     3,
    'Benign':            3,
}

ACMG_COLORS = {
    'Pathogenic':        'danger',
    'Likely_pathogenic': 'warning',
    'VUS':               'secondary',
    'Likely_benign':     'info',
    'Benign':            'success',
}

# OMIM gene-phenotype map (for report enrichment)
OMIM_PHENOTYPES = {
    'MYH7':   {'mim': '160760', 'phenotype': 'HCM1; DCM1S; LVNC4 (beta-myosin heavy chain)'},
    'MYBPC3': {'mim': '600958', 'phenotype': 'HCM4; DCM1MM (myosin binding protein C)'},
    'TNNT2':  {'mim': '191010', 'phenotype': 'HCM2; DCM1D; LVNC6 (cardiac troponin T)'},
    'TNNI3':  {'mim': '191044', 'phenotype': 'HCM7; RCM1 (cardiac troponin I)'},
    'TPM1':   {'mim': '191010', 'phenotype': 'HCM3; DCM1Y; LVNC9 (tropomyosin alpha-1)'},
    'ACTC1':  {'mim': '102540', 'phenotype': 'HCM11; DCM1R; LVNC2 (actin alpha cardiac)'},
    'MYL2':   {'mim': '160781', 'phenotype': 'HCM10 (myosin regulatory light chain 2)'},
    'MYL3':   {'mim': '160790', 'phenotype': 'HCM8 (myosin essential light chain 3)'},
    'TTN':    {'mim': '188840', 'phenotype': 'DCM1G; HCM; ARVC; LVNC (titin)'},
    'LMNA':   {'mim': '150330', 'phenotype': 'DCM1A; Emery-Dreifuss MD (lamin A/C)'},
    'SCN5A':  {'mim': '600163', 'phenotype': 'DCM1E; Brugada syndrome 1; LQT3'},
    'PLN':    {'mim': '172405', 'phenotype': 'DCM1P (phospholamban)'},
    'DSP':    {'mim': '125647', 'phenotype': 'ARVC8; DCM with woolly hair (desmoplakin)'},
    'PKP2':   {'mim': '602861', 'phenotype': 'ARVC9 (plakophilin-2)'},
    'DSG2':   {'mim': '125671', 'phenotype': 'ARVC10 (desmoglein-2)'},
    'DSC2':   {'mim': '125645', 'phenotype': 'ARVC11 (desmocollin-2)'},
    'JUP':    {'mim': '173325', 'phenotype': 'ARVC12; Naxos disease (junctional plakoglobin)'},
    'RBM20':  {'mim': '613171', 'phenotype': 'DCM1DD (RNA binding motif 20)'},
    'BAG3':   {'mim': '603883', 'phenotype': 'DCM1HH (BAG cochaperone 3)'},
    'DES':    {'mim': '125660', 'phenotype': 'DCM1I; HCM (desmin)'},
    'FLNC':   {'mim': '102565', 'phenotype': 'HCM26; DCM; Distal myopathy (filamin C)'},
    'GLA':    {'mim': '300644', 'phenotype': 'Fabry disease — X-linked HCM mimicker'},
    'LAMP2':  {'mim': '309060', 'phenotype': 'Danon disease — X-linked HCM (LAMP2)'},
    'PTPN11': {'mim': '176876', 'phenotype': 'Noonan syndrome 1; HCM (RASopathy)'},
    'RAF1':   {'mim': '164760', 'phenotype': 'Noonan syndrome 5; HCM (RASopathy)'},
    'KRAS':   {'mim': '190070', 'phenotype': 'Noonan syndrome 3; HCM (RASopathy)'},
    'BRAF':   {'mim': '164757', 'phenotype': 'Noonan syndrome 7; HCM (RASopathy)'},
    'MAP2K1': {'mim': '176872', 'phenotype': 'CFC syndrome 3; HCM (RASopathy)'},
    'HRAS':   {'mim': '190020', 'phenotype': 'Costello syndrome; HCM (RASopathy)'},
    'FHL1':   {'mim': '300163', 'phenotype': 'X-linked myopathy; HCM (FHL1)'},
    'VCL':    {'mim': '193065', 'phenotype': 'DCM1W; HCM (vinculin)'},
    'NEXN':   {'mim': '613121', 'phenotype': 'DCM1CC (nexilin)'},
    'ABCC9':  {'mim': '601439', 'phenotype': 'DCM10; Cantú syndrome (SUR2)'},
    'LDB3':   {'mim': '605906', 'phenotype': 'DCM1C; LVNC3 (LIM domain binding 3)'},
    'CSRP3':  {'mim': '600824', 'phenotype': 'HCM12; DCM (muscle LIM protein)'},
    'EMD':    {'mim': '300384', 'phenotype': 'Emery-Dreifuss MD X-linked; DCM (emerin)'},
    'DTNA':   {'mim': '601239', 'phenotype': 'LVNC1 (dystrobrevin alpha)'},
    'TAZ':    {'mim': '300394', 'phenotype': 'Barth syndrome — X-linked DCM/LVNC (tafazzin)'},
    'ACAD9':  {'mim': '611103', 'phenotype': 'Mito complex I deficiency; HCM (ACAD9)'},
    'TMEM43': {'mim': '612048', 'phenotype': 'ARVC5 (TMEM43)'},
    'KCNQ1':  {'mim': '607542', 'phenotype': 'LQT1; Short QT2 (KCNQ1)'},
    'KCNH2':  {'mim': '613688', 'phenotype': 'LQT2; Short QT1 (KCNH2)'},
}


def parse_snpeff_ann(ann_raw: str) -> list[dict]:
    """Parse snpEff ANN= INFO field."""
    anns = []
    for entry in ann_raw.replace('ANN=', '').split(','):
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


def classify_variant_class(effect: str, impact: str) -> str:
    e = effect.lower()
    if 'stop_gained' in e or 'stop_lost' in e:
        return 'Nonsense/Stop'
    if 'frameshift' in e:
        return 'Frameshift'
    if 'splice' in e:
        return 'Splice site'
    if 'missense' in e:
        return 'Missense'
    if 'synonymous' in e and 'non_synonymous' not in e:
        return 'Synonymous'
    if 'inframe' in e:
        return 'In-frame indel'
    if '5_prime_utr' in e or '3_prime_utr' in e:
        return 'UTR'
    if 'intron' in e:
        return 'Intronic'
    if 'upstream' in e or 'downstream' in e:
        return 'Regulatory'
    return impact.capitalize() if impact else 'Other'


def load_acmg_tsv(tsv_file: Path) -> dict:
    """Load ACMG classification TSV → dict keyed by (chrom, pos, ref, alt)."""
    acmg = {}
    if not tsv_file.exists():
        return acmg
    with open(tsv_file) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            try:
                row = dict(zip(
                    ['chrom', 'pos', 'ref', 'alt', 'gene', 'disease', 'omim_id',
                     'omim_phenotype', 'hgvs_c', 'hgvs_p', 'effect', 'impact',
                     'gnomAD_AF', 'ClinVar', 'ClinVar_stars', 'CADD', 'SIFT',
                     'PolyPhen', 'acmg_class', 'criteria', 'evidence'],
                    line.strip().split('\t')
                ))
                key = (row['chrom'], row['pos'], row['ref'], row['alt'])
                acmg[key] = row
            except Exception:
                pass  # skip malformed lines (header or bad split)
    return acmg


def process_cardio_tsv(tsv_file: Path, gene_panel: dict, acmg_lookup: dict) -> list[dict]:
    """Process one cardio-filtered TSV, enriching with ACMG data."""
    variants = []

    try:
        with open(tsv_file) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 7:
                    continue

                chrom, pos, vid, ref, alt, qual, filt = parts[:7]
                ann_raw = parts[7] if len(parts) > 7 else ''
                anns    = parse_snpeff_ann(ann_raw) if ann_raw else []

                # Pick top annotation in the cardio gene panel
                anns_sorted = sorted(anns, key=lambda a: IMPACT_RANK.get(a.get('impact', ''), 0), reverse=True)
                top_ann = next((a for a in anns_sorted if a.get('gene') in gene_panel), None)
                if top_ann is None:
                    continue

                gene      = top_ann['gene']
                gene_info = gene_panel[gene]
                var_class = classify_variant_class(top_ann['effect'], top_ann['impact'])
                hgvs_p    = top_ann.get('hgvs_p', '')

                # Enrich with ACMG data
                key = (chrom, pos, ref, alt)
                acmg = acmg_lookup.get(key, {})

                # OMIM data
                omim = OMIM_PHENOTYPES.get(gene, {})

                clinvar_url = ''
                if acmg.get('ClinVar', '.') not in ('.', '', 'NA'):
                    clinvar_url = f"https://www.ncbi.nlm.nih.gov/clinvar/?term={gene}+AND+{alt}[alt]"

                try:
                    af = float(acmg.get('gnomAD_AF', '.'))
                    gnomad_af_str = f'{af:.6f}' if af < 0.001 else f'{af:.4f}'
                except (ValueError, TypeError):
                    gnomad_af_str = acmg.get('gnomAD_AF', '.')

                acmg_cls  = acmg.get('acmg_class', 'VUS')
                tier      = ACMG_TIER.get(acmg_cls, 2)

                variants.append({
                    'chrom':          chrom,
                    'pos':            int(pos) if pos.isdigit() else pos,
                    'ref':            ref,
                    'alt':            alt,
                    'qual':           float(qual) if qual not in ('.', '') else 0,
                    'filter':         filt,
                    'gene':           gene,
                    'disease':        gene_info.get('disease', ''),
                    'panel':          gene_info.get('panel', ''),
                    'effect':         top_ann['effect'],
                    'impact':         top_ann['impact'],
                    'variant_class':  var_class,
                    'hgvs_c':         top_ann.get('hgvs_c', ''),
                    'hgvs_p':         hgvs_p,
                    'gnomAD_AF':      gnomad_af_str,
                    'ClinVar':        acmg.get('ClinVar', '.'),
                    'ClinVar_stars':  acmg.get('ClinVar_stars', 0),
                    'ClinVar_url':    clinvar_url,
                    'CADD':           acmg.get('CADD', '.'),
                    'SIFT':           acmg.get('SIFT', '.'),
                    'PolyPhen':       acmg.get('PolyPhen', '.'),
                    'acmg_class':     acmg_cls,
                    'acmg_criteria':  acmg.get('criteria', ''),
                    'clinical_tier':  tier,
                    'omim_id':        omim.get('mim', gene_info.get('omim', '')),
                    'omim_phenotype': omim.get('phenotype', gene_info.get('notes', '')),
                    'notes':          gene_info.get('notes', ''),
                })

    except Exception as e:
        print(f"  Warning: error parsing {tsv_file}: {e}", file=sys.stderr)

    return variants


def summarize_variants(all_variants: list[dict]) -> dict:
    if not all_variants:
        return {}

    gene_counts    = defaultdict(int)
    gene_impacts   = defaultdict(lambda: defaultdict(int))
    condition_cnts = defaultdict(int)
    class_counts   = defaultdict(int)
    acmg_counts    = defaultdict(int)
    tier_counts    = defaultdict(int)

    for v in all_variants:
        gene_counts[v['gene']] += 1
        gene_impacts[v['gene']][v['impact']] += 1
        for cond in v.get('disease', '').split(','):
            condition_cnts[cond.strip()] += 1
        class_counts[v['variant_class']] += 1
        acmg_counts[v['acmg_class']] += 1
        tier_counts[f"Tier{v['clinical_tier']}"] += 1

    # Prioritized variants: Tier 1 → high/moderate impact → then by CADD
    def sort_key(v):
        return (v['clinical_tier'],
                -IMPACT_RANK.get(v['impact'], 0),
                -float(v['CADD']) if v['CADD'] not in ('.', '', 'NA') else 0)

    tier1_vars = [v for v in all_variants if v['clinical_tier'] == 1]
    tier2_vars = [v for v in all_variants if v['clinical_tier'] == 2
                  and v['impact'] in ('HIGH', 'MODERATE')]

    prioritized = sorted(tier1_vars, key=sort_key) + sorted(tier2_vars, key=sort_key)

    return {
        'total_variants':     len(all_variants),
        'tier1_p_lp':         tier_counts.get('Tier1', 0),
        'tier2_vus':          tier_counts.get('Tier2', 0),
        'tier3_benign':       tier_counts.get('Tier3', 0),
        'high_moderate':      sum(1 for v in all_variants if v['impact'] in ('HIGH', 'MODERATE')),
        'by_acmg':            dict(sorted(acmg_counts.items())),
        'by_gene':            dict(sorted(gene_counts.items(), key=lambda x: x[1], reverse=True)),
        'by_condition':       dict(sorted(condition_cnts.items(), key=lambda x: x[1], reverse=True)),
        'by_variant_class':   dict(sorted(class_counts.items(), key=lambda x: x[1], reverse=True)),
        'gene_impact_matrix': {g: dict(impacts) for g, impacts in gene_impacts.items()},
        # Tier 1 (Likely_pathogenic/Pathogenic) is the report's actionable-findings list —
        # never truncate it, regardless of how many variants any single gene contributes
        # (e.g. TTN's large truncating-variant burden can otherwise silently crowd a fixed
        # cap and hide real Tier 1 hits in other genes — this happened in practice: with a
        # naive top-75 slice, 111/117 Tier 1 hits being TTN pushed MYBPC3/PKP2/DSP/DSC2's
        # 6 combined real Tier 1 findings out entirely). Tier 2 (VUS) is capped since there
        # are tens of thousands of them and they aren't individually actionable the way
        # Tier 1 is — the aggregate VUS count is already reported separately.
        'prioritized_variants': [
            {k: v.get(k, '') for k in (
                'chrom', 'pos', 'ref', 'alt', 'gene', 'disease',
                'impact', 'variant_class', 'hgvs_p', 'hgvs_c',
                'gnomAD_AF', 'ClinVar', 'ClinVar_stars', 'ClinVar_url',
                'CADD', 'SIFT', 'PolyPhen',
                'acmg_class', 'acmg_criteria', 'clinical_tier',
                'omim_id', 'omim_phenotype', 'notes', 'supporting_callers'
            )}
            for v in prioritized[:len(tier1_vars) + 50]
        ],
    }


def _bcftools_count(vcf_path: Path, region_bed: Path = None) -> int:
    """Count PASS variant records in a VCF, optionally restricted to a BED of regions."""
    cmd = ['bcftools', 'view', '-H', '-f', 'PASS,.']
    if region_bed is not None and region_bed.exists():
        cmd += ['-R', str(region_bed)]
    cmd.append(str(vcf_path))
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        return sum(1 for line in proc.stdout.splitlines() if line)
    except Exception as e:
        print(f"  Warning: bcftools count failed for {vcf_path}: {e}", file=sys.stderr)
        return -1


def count_gnomad_mid_coverage(results_dir: Path, panel_bed: str = None) -> dict:
    """Real count of how many panel variants actually got a Middle Eastern gnomAD
    frequency (gnomAD_AF_mid) — backs the report's multi-ethnic-AF claim with an
    actual number instead of leaving it as an unevidenced assertion. Uses the
    bcftools-annotated cohort VCF (genome-wide caller, so it's the superset)."""
    vcf = results_dir / "04_variants" / "bcftools" / "annotated" / "cohort.bcftools.gnomad.vcf.gz"
    if not vcf.exists() or not panel_bed:
        return {}
    try:
        cmd_total = ['bcftools', 'view', '-H', '-R', str(panel_bed), str(vcf)]
        total = subprocess.run(cmd_total, capture_output=True, text=True, check=True)
        n_total = sum(1 for line in total.stdout.splitlines() if line)
        cmd_mid = ['bcftools', 'view', '-H', '-R', str(panel_bed),
                   '-i', 'INFO/gnomAD_AF_mid!="."', str(vcf)]
        mid = subprocess.run(cmd_mid, capture_output=True, text=True, check=True)
        n_mid = sum(1 for line in mid.stdout.splitlines() if line)
        return {'panel_variants_total': n_total, 'with_gnomad_af_mid': n_mid}
    except Exception as e:
        print(f"  Warning: gnomAD_AF_mid coverage check failed: {e}", file=sys.stderr)
        return {}


def load_pbwdl_summary(results_dir: Path, gene_panel_bed: str = None) -> dict:
    """Summarize the pbWDL (HiFi-human-WGS-WDL) cohort outputs with real counts.

    pbWDL's DeepVariant/pbsv calls are NOT run through the same ACMG/ClinVar
    annotation chain as GATK/bcftools (that would require a separate
    annotation pipeline pass), so they can't be tiered into 'callers'/
    'consensus' yet. This gives honest, verifiable summary numbers from the
    actual cohort VCFs instead of pbWDL being unmentioned in the analysis
    (previously it only appeared as a label in the report's pipeline diagram
    — confirmed 2026-07-26 it fed into zero actual report statistics).
    """
    pbwdl_dir = results_dir / "04_variants" / "pbwdl"
    summary = {
        'n_samples_completed': 0,
        'sample_ids': [],
        'cohort_snv_vcf': None,
        'cohort_sv_vcf': None,
        'total_snv_variants': None,
        'panel_snv_variants': None,
        'total_sv_variants': None,
    }
    if not pbwdl_dir.exists():
        return summary

    sample_ids = sorted(
        p.parent.name for p in pbwdl_dir.glob("*/*.pbwdl.small_variants.vcf.gz")
    )
    summary['n_samples_completed'] = len(sample_ids)
    summary['sample_ids'] = sample_ids

    panel_bed = Path(gene_panel_bed) if gene_panel_bed else None

    snv_vcf = pbwdl_dir / "cohort.pbwdl.merged.vcf.gz"
    if snv_vcf.exists():
        summary['cohort_snv_vcf'] = str(snv_vcf)
        summary['total_snv_variants'] = _bcftools_count(snv_vcf)
        if panel_bed is not None:
            summary['panel_snv_variants'] = _bcftools_count(snv_vcf, panel_bed)

    sv_vcf = pbwdl_dir / "cohort.pbwdl.sv.merged.vcf.gz"
    if sv_vcf.exists():
        summary['cohort_sv_vcf'] = str(sv_vcf)
        summary['total_sv_variants'] = _bcftools_count(sv_vcf)

    return summary


def load_gene_panel(tsv_path: str) -> dict:
    genes = {}
    with open(tsv_path) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            gene_key = row.get('gene') or row.get('approved_symbol') or row.get('Gene')
            if gene_key:
                genes[gene_key] = row
    return genes


def load_cnv_data(results_dir: Path) -> dict:
    """Load CNV data from CNVkit/Spectre/pbWDL-sawfish cardio TSVs."""
    cnv_events = []
    cnv_tsvs = list(results_dir.glob('06_cnv/**/*.cardio_cnv.tsv'))
    n_samples_scanned = len(cnv_tsvs)
    for tsv in cnv_tsvs:
        with open(tsv) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) >= 3 and parts[0] != 'sample':
                    try:
                        cnv_events.append({
                            'sample':   parts[0] if len(parts) > 0 else '',
                            'gene':     parts[1] if len(parts) > 1 else '',
                            'chrom':    parts[2] if len(parts) > 2 else '',
                            'start':    parts[3] if len(parts) > 3 else '',
                            'end':      parts[4] if len(parts) > 4 else '',
                            'size_kb':  parts[5] if len(parts) > 5 else '',
                            'cn':       parts[6] if len(parts) > 6 else '',
                            'cnv_type': parts[7] if len(parts) > 7 else '',
                        })
                    except Exception:
                        pass
    return {
        'total_events':       len(cnv_events),
        'events':             cnv_events,
        'n_samples_scanned':  n_samples_scanned,   # >0 means CNV analysis genuinely ran, even if 0 events found
        'by_gene':      {g: [c for c in cnv_events if g in c.get('gene', '')] for g in set(
            g for c in cnv_events for g in c.get('gene', '').split(',')
        )},
    }


def main(results_dir: str, gene_panel_tsv: str, output_json: str, panel_bed: str = None):
    print(f"Analyzing cardiomyopathy variants in: {results_dir}")
    results    = Path(results_dir)
    gene_panel = load_gene_panel(gene_panel_tsv)

    analysis = {
        'callers':          {},
        'consensus':        {},
        'gene_panel_info':  {g: row for g, row in gene_panel.items()},
        'omim_phenotypes':  OMIM_PHENOTYPES,
        'cnv':              load_cnv_data(results),
        'pbwdl':            load_pbwdl_summary(results, panel_bed),
        'gnomad_mid_coverage': count_gnomad_mid_coverage(results, panel_bed),
    }

    all_variants_by_key = {}  # key → variant (for consensus)

    for caller in ['gatk', 'bcftools', 'freebayes', 'deepvariant', 'clair3']:
        # Load ACMG TSV for this caller (if it exists)
        acmg_tsvs   = list(results.glob(f"04_variants/{caller}/acmg/*.acmg.tsv"))
        acmg_lookup  = {}
        for acmg_tsv in acmg_tsvs:
            acmg_lookup.update(load_acmg_tsv(acmg_tsv))

        # Load cardio-filtered TSVs
        ext_tsvs  = list(results.glob(f"04_variants/{caller}/cardio/*.cardio_extended.tsv"))
        core_tsvs = list(results.glob(f"04_variants/{caller}/cardio/*.cardio_core.tsv"))

        if not ext_tsvs and not core_tsvs:
            continue

        caller_variants = []
        for tsv in ext_tsvs + core_tsvs:
            caller_variants.extend(process_cardio_tsv(tsv, gene_panel, acmg_lookup))

        # Deduplicate within caller
        seen = set()
        unique_variants = []
        for v in caller_variants:
            key = (v['chrom'], v['pos'], v['ref'], v['alt'], v['gene'])
            if key not in seen:
                seen.add(key)
                unique_variants.append(v)

        analysis['callers'][caller] = summarize_variants(unique_variants)

        # Track for consensus/priority (key → most-severe variant seen + which callers hit it).
        # Keep whichever caller's classification is MOST clinically severe (lowest
        # clinical_tier number) when callers disagree at the same position — never let
        # a later caller's milder call silently overwrite an earlier caller's Tier 1
        # finding, and never let insertion order (dict/caller-loop order) decide which
        # classification wins. Confirmed 2026-07-26: before this fix, whichever caller
        # was processed FIRST (gatk) always "won" regardless of severity, which is how
        # bcftools' 14 Likely Pathogenic calls were silently dropped from the union in
        # an earlier version of this fix (only 7 survived) even though tier1_priority
        # was meant to keep ALL of them.
        for v in unique_variants:
            key = (v['chrom'], v['pos'], v['ref'], v['alt'])
            if key not in all_variants_by_key:
                all_variants_by_key[key] = {'variant': v, 'callers': []}
            elif v['clinical_tier'] < all_variants_by_key[key]['variant']['clinical_tier']:
                all_variants_by_key[key]['variant'] = v
            all_variants_by_key[key]['callers'].append(caller)

    # Consensus: variants called by ≥2 callers (kept as a separate, stricter, clearly
    # labelled reference set — NOT used for any headline number, to avoid the
    # inconsistency of mixing "any caller" Tier 1 counts with "≥2 caller" Tier 2/3
    # counts in the same summary, confirmed confusing 2026-07-29).
    n_callers_min = 2
    consensus_variants = []
    for entry in all_variants_by_key.values():
        if len(entry['callers']) >= n_callers_min:
            v = dict(entry['variant'])
            v['supporting_callers'] = sorted(entry['callers'])
            consensus_variants.append(v)

    analysis['consensus'] = summarize_variants(consensus_variants)
    analysis['consensus']['n_callers_agreement'] = n_callers_min

    # Priority summary: the single source of truth for ALL headline numbers (hero
    # metrics, ACMG Classification Distribution, Prioritised Variants table) — the
    # most-severe classification found by ANY caller at each position, so a Tier 1
    # finding from a single caller is never hidden just because a second caller
    # didn't independently confirm it, or because 'consensus' only tracks ≥2-caller
    # agreement. Confirmed 2026-07-26: bcftools alone found 14 Likely Pathogenic
    # variants (12 TTN frameshifts, DSP p.Met1fs, MYBPC3 p.Gln469fs) that a
    # consensus-only view showed as 0.
    priority_variants = []
    for entry in all_variants_by_key.values():
        v = dict(entry['variant'])
        v['supporting_callers'] = sorted(entry['callers'])
        v['n_callers_supporting'] = len(entry['callers'])
        priority_variants.append(v)

    analysis['priority'] = summarize_variants(priority_variants)
    analysis['priority']['description'] = (
        'Most-severe ACMG classification found by ANY caller at each position — the '
        'source for all headline Tier 1/2/3 counts in the report. Each variant lists '
        'which caller(s) support it; a single-caller finding is not independently '
        'confirmed. See "consensus" for the stricter ≥2-caller-agreement-only view.'
    )

    tier1_variants = sorted(
        [v for v in priority_variants if v['clinical_tier'] == 1],
        key=lambda v: (-v['n_callers_supporting'], -IMPACT_RANK.get(v['impact'], 0))
    )
    analysis['tier1_priority'] = {
        'description': 'Union of Tier 1 (Pathogenic/Likely Pathogenic) variants from ANY caller — '
                        'not limited to variants confirmed by ≥2 callers. Each entry lists which '
                        'caller(s) support it.',
        'total': len(tier1_variants),
        'variants': tier1_variants,
    }

    # Summary stats for report
    t1 = analysis['priority'].get('tier1_p_lp', 0)
    t2 = analysis['priority'].get('tier2_vus', 0)
    t3 = analysis['priority'].get('tier3_benign', 0)
    n_total = analysis['priority'].get('total_variants', 0)

    print(f"  Total unique variants (extended panel, any caller):  {n_total}")
    print(f"  Tier 1 (Pathogenic/LP, any caller):     {t1}")
    print(f"  Tier 2 (VUS):               {t2}")
    print(f"  Tier 3 (Benign/LB):         {t3}")
    if analysis['cnv']['total_events'] > 0:
        print(f"  CNV events (cardio panel):  {analysis['cnv']['total_events']}")

    out = Path(output_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w') as f:
        json.dump(analysis, f, indent=2, default=str)
    print(f"  Analysis saved: {out}")


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--results', default='results')
    parser.add_argument('--genes',   default='assets/cardiac_pipeline_gene_table.tsv')
    parser.add_argument('--output',  default='results/cardio_analysis.json')
    parser.add_argument('--panel-bed', default=None,
                         help='Cardiomyopathy panel BED (e.g. gatk_intervals) — used to count pbWDL variants within the panel')
    args = parser.parse_args()
    main(args.results, args.genes, args.output, args.panel_bed)
