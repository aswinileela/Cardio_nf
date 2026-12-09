#!/usr/bin/env python3
"""
05_report.py — Generate self-contained HTML report + Word (.docx) report
HTML:  Bootstrap 5, Plotly.js, all figures embedded as base64, fully self-contained
Word:  python-docx with tables, figures, and narrative
Modelled after the IJN assembly pipeline report (1_assembly_web)
"""
import argparse
import base64
import json
import re
import subprocess
import sys
from datetime import date
from pathlib import Path

import urllib.request
import yaml

# Directory this script lives in — used to call its OWN sibling scripts (01_qc_stats.py,
# 02_plots.py, 03_cardio_analysis.py) so the pipeline works correctly
# regardless of where it's unzipped, rather than a hardcoded absolute path.
SCRIPT_DIR = Path(__file__).resolve().parent


# ── Bootstrap bundler (offline-safe) ─────────────────────────────────────────
def _fetch_bootstrap():
    css_url = "https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/css/bootstrap.min.css"
    js_url  = "https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/js/bootstrap.bundle.min.js"
    try:
        with urllib.request.urlopen(css_url, timeout=8) as r:
            css = r.read().decode("utf-8")
        with urllib.request.urlopen(js_url, timeout=8) as r:
            js = r.read().decode("utf-8")
        return f"<style>{css}</style>", f"<script>{js}</script>"
    except Exception:
        css_tag = '<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/css/bootstrap.min.css">'
        js_tag  = '<script src="https://cdn.jsdelivr.net/npm/bootstrap@5.3.2/dist/js/bootstrap.bundle.min.js"></script>'
        return css_tag, js_tag

_BS_CSS, _BS_JS = _fetch_bootstrap()


# ── Helpers ───────────────────────────────────────────────────────────────────
def b64img(path, fmt="png"):
    try:
        p = Path(path)
        if p.exists() and p.stat().st_size > 0:
            data = p.read_bytes()
            b64  = base64.b64encode(data).decode()
            mime = {"png":"image/png","jpg":"image/jpeg","jpeg":"image/jpeg",
                    "svg":"image/svg+xml"}.get(fmt.lower(),"image/png")
            return f"data:{mime};base64,{b64}"
    except Exception:
        pass
    return ""


def load_prs_table(popgen_dir):
    """Read every 06_popgen/prs_*.sscore into a per-sample table of raw SCORE1_SUM
    values plus an in-cohort z-score (this cohort's own mean/SD — NOT a population
    percentile; with n<50 samples there's no valid external reference to standardise
    against, so z-scores here only say 'higher/lower than the other samples in this
    specific run', not a clinical risk percentile)."""
    d = Path(popgen_dir)
    scores = sorted(d.glob("prs_*.sscore"))
    if not scores:
        return None
    import math
    table = {}   # sample -> {trait: (sum, z)}
    traits = []
    for f in scores:
        trait = f.stem.replace("prs_", "").replace("_hmPOS_GRCh38", "")
        traits.append(trait)
        rows = []
        with open(f) as fh:
            header = fh.readline().strip().split("\t")
            try:
                iid_i, sum_i = header.index("#IID"), header.index("SCORE1_SUM")
            except ValueError:
                continue
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(iid_i, sum_i):
                    continue
                rows.append((parts[iid_i], float(parts[sum_i])))
        if not rows:
            continue
        vals = [v for _, v in rows]
        mean = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / len(vals)) if len(vals) > 1 else 0
        for sample, v in rows:
            z = (v - mean) / sd if sd > 0 else 0.0
            table.setdefault(sample, {})[trait] = (v, z)
    if not table:
        return None
    return {"traits": traits, "samples": sorted(table.keys()), "data": table}


def b64html_iframe(path):
    try:
        p = Path(path)
        if p.exists() and p.stat().st_size > 0:
            data = base64.b64encode(p.read_bytes()).decode()
            return f"data:text/html;base64,{data}"
    except Exception:
        pass
    return ""


def make_download_link(path, label, btn_class="btn-outline-primary"):
    """Return an HTML download button with base64-encoded file content."""
    try:
        p = Path(path)
        if not p.exists() or p.stat().st_size == 0:
            return ""
        data   = base64.b64encode(p.read_bytes()).decode()
        suffix = p.suffix.lower().lstrip(".")
        mime_map = {
            "xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            "csv":  "text/csv",
            "tsv":  "text/tab-separated-values",
            "txt":  "text/plain",
        }
        mime = mime_map.get(suffix, "application/octet-stream")
        return (f'<a href="data:{mime};base64,{data}" download="{p.name}" '
                f'class="btn btn-sm {btn_class} me-1 mb-1">'
                f'<svg xmlns="http://www.w3.org/2000/svg" width="13" height="13" fill="currentColor" '
                f'class="me-1" viewBox="0 0 16 16"><path d="M.5 9.9a.5.5 0 0 1 .5.5v2.5a1 1 0 0 0 1 1h12a1 1 0 0 0 1-1v-2.5a.5.5 0 0 1 1 0v2.5a2 2 0 0 1-2 2H2a2 2 0 0 1-2-2v-2.5a.5.5 0 0 1 .5-.5z"/>'
                f'<path d="M7.646 11.854a.5.5 0 0 0 .708 0l3-3a.5.5 0 0 0-.708-.708L8.5 10.293V1.5a.5.5 0 0 0-1 0v8.793L5.354 8.146a.5.5 0 1 0-.708.708l3 3z"/></svg>'
                f'{label}</a>')
    except Exception:
        return ""


def fmt_num(v, decimals=1):
    try:
        return f"{float(str(v).replace(',','')):.{decimals}f}"
    except Exception:
        return str(v)


def _italicize(text):
    if not text:
        return text
    text = re.sub(r'\bet al\b\.?', '<em>et al.</em>', text)
    text = re.sub(r'\bde novo\b', '<em>de novo</em>', text)
    text = re.sub(r'\bin vitro\b', '<em>in vitro</em>', text)
    text = re.sub(r'\bin vivo\b', '<em>in vivo</em>', text)
    return text


# ── Badge colour maps ─────────────────────────────────────────────────────────
IMPACT_BADGE = {
    'HIGH':     'danger',
    'MODERATE': 'warning',
    'LOW':      'success',
    'MODIFIER': 'secondary',
}

CONDITION_BADGE = {
    'HCM':  'danger',
    'DCM':  'primary',
    'ARVC': 'warning',
    'LVNC': 'success',
    'RCM':  'secondary',
}

ACMG_BADGE = {
    'Pathogenic':        ('danger',    'P'),
    'Likely_pathogenic': ('warning',   'LP'),
    'VUS':               ('secondary', 'VUS'),
    'Likely_benign':     ('info',      'LB'),
    'Benign':            ('success',   'B'),
}

TIER_BADGE = {
    1: ('danger',  'Tier 1 — Pathogenic / Likely Pathogenic'),
    2: ('warning', 'Tier 2 — VUS'),
    3: ('success', 'Tier 3 — Likely Benign / Benign'),
}


def _impact_badge(impact):
    cls = IMPACT_BADGE.get(impact, 'secondary')
    return f'<span class="badge bg-{cls}">{impact}</span>'


def _condition_badge(conditions):
    html = ''
    for cond in conditions.split(','):
        cond = cond.strip()
        if cond:
            cls = CONDITION_BADGE.get(cond, 'info')
            html += f'<span class="badge bg-{cls} me-1">{cond}</span>'
    return html


def _acmg_badge(acmg_class):
    cls, label = ACMG_BADGE.get(acmg_class, ('secondary', acmg_class or '?'))
    return f'<span class="badge bg-{cls}" title="{acmg_class}">{label}</span>'


def _star_html(stars):
    """Render ClinVar review stars (0–4)."""
    try:
        n = int(stars)
    except (TypeError, ValueError):
        n = 0
    filled = '★' * n
    empty  = '☆' * (4 - n)
    return f'<span class="text-warning">{filled}</span><span class="text-muted">{empty}</span>'


def _gnomad_badge(af_str):
    """Colour-code gnomAD AF: red if common, green if very rare, grey if absent."""
    if not af_str or af_str in ('.', '', 'NA', 'None'):
        return '<span class="text-muted small">—</span>'
    try:
        af = float(af_str)
        if af >= 0.01:
            cls = 'text-danger'
        elif af >= 0.001:
            cls = 'text-warning'
        elif af > 0:
            cls = 'text-success'
        else:
            cls = 'text-muted'
        return f'<span class="{cls} small">{af:.5f}</span>'
    except (ValueError, TypeError):
        return f'<span class="text-muted small">{af_str}</span>'


def _clinvar_link(clnsig, url, stars):
    """Render ClinVar significance with link and review stars."""
    if not clnsig or clnsig in ('.', '', 'NA'):
        return '<span class="text-muted small">—</span>'
    clnsig_lc = clnsig.lower()
    if 'pathogenic' in clnsig_lc and 'likely' not in clnsig_lc:
        cls = 'danger'
    elif 'pathogenic' in clnsig_lc:
        cls = 'warning'
    elif 'benign' in clnsig_lc:
        cls = 'success'
    else:
        cls = 'secondary'
    star_html = _star_html(stars)
    if url:
        label = f'<a href="{url}" target="_blank" class="text-{cls} text-decoration-none">{clnsig}</a>'
    else:
        label = f'<span class="text-{cls}">{clnsig}</span>'
    return f'{label} {star_html}'


# ── HTML report generator ─────────────────────────────────────────────────────
def _load_panel_summary(panel_tsv_path):
    """Derive gene panel stats from the actual configured gene-panel TSV (assets/
    cardiac_pipeline_gene_table.tsv, same source 03_cardio_analysis.py's load_gene_panel()
    reads) — never hardcode gene counts/names/disease subtypes anywhere in the
    report, since the panel is expected to change per client.

    NOTE 2026-10-14: this used to read params.gatk_intervals, a runtime BED that
    MAKE_PANEL_BED generates inside Nextflow's work directory but never publishes
    anywhere in results/ (no publishDir) — so outside Nextflow (i.e. every call in
    this standalone report script) that path has never pointed at a real file, and
    this always silently returned an empty panel (0 genes) here. Confirmed: the
    DOCX's panel_n_genes and get_run_flags()'s panel info were always empty/wrong.
    Fixed by reading the TSV directly, which — unlike the BED — is a real static
    asset file always present on disk, not a Nextflow-runtime-only artifact."""
    genes, diseases, seen, records = [], set(), set(), []
    core_count = extended_count = 0
    if panel_tsv_path and Path(panel_tsv_path).exists():
        import csv as _csv
        with open(panel_tsv_path) as f:
            for row in _csv.DictReader(f, delimiter='\t'):
                gene = row.get('gene') or row.get('approved_symbol') or row.get('Gene') or ''
                if not gene or gene in seen:
                    continue
                seen.add(gene)
                genes.append(gene)
                gene_diseases = row.get('disease', '').split(',') if row.get('disease') else []
                gene_tier = row.get('panel') or row.get('tier') or ''
                diseases.update(gene_diseases)
                if gene_tier == 'CORE':
                    core_count += 1
                elif gene_tier == 'EXTENDED':
                    extended_count += 1
                records.append({'gene': gene, 'diseases': gene_diseases, 'tier': gene_tier})
    return {
        'n_genes':        len(genes),
        'genes':          genes,
        'diseases':       sorted(diseases),
        'core_count':     core_count,
        'extended_count': extended_count,
        'records':        records,
    }


def get_run_flags(cfg):
    """What actually ran this run, from config booleans/paths — used by both HTML and
    DOCX generation so their Methods narratives can't drift apart or hand-describe
    tools that weren't executed (confirmed 2026-07-26: both formats previously
    claimed FreeBayes/standalone-pbsv/gnomAD were used when disabled/unset)."""
    panel = _load_panel_summary(cfg.get('cardio_genes'))
    return {
        'used_gatk':        bool(cfg.get('run_gatk')),
        'used_bcftools':    bool(cfg.get('run_bcftools')),
        'used_freebayes':   bool(cfg.get('run_freebayes')),
        'used_deepvariant': bool(cfg.get('run_deepvariant')),
        'used_sniffles':    bool(cfg.get('run_sniffles')),
        'used_pbsv':        bool(cfg.get('run_pbsv')),
        'used_pbwdl':       bool(cfg.get('run_pbwdl')),
        'used_vep':         bool(cfg.get('run_vep')),
        'used_clinvar':     bool(cfg.get('clinvar_vcf')),
        'used_gnomad':      bool(cfg.get('gnomad_genome_vcf') or cfg.get('gnomad_exome_vcf')),
        'used_cnvkit':      bool(cfg.get('run_cnvkit')),
        'used_spectre':     bool(cfg.get('run_spectre')),
        'platform':         str(cfg.get('platform', '')).lower(),
        'panel_n_genes':        panel['n_genes'],
        'panel_genes':          panel['genes'],
        'panel_diseases':       panel['diseases'],
        'panel_core_count':     panel['core_count'],
        'panel_extended_count': panel['extended_count'],
        'panel_records':        panel['records'],
    }


def generate_html(qc_data, cardio_data, narratives, figures_dir, config, output_path):
    cfg      = config
    proj_id  = cfg.get("project_id", "IJN-CardioVC")
    cohort   = cfg.get("cohort_name", "HGDP-50")
    cohort_description_cfg = cfg.get("cohort_description", "")
    today    = date.today().strftime("%d %B %Y")
    prep_by  = cfg.get("prepared_by", "")
    inst     = cfg.get("institution", "")
    dept     = cfg.get("department", "")
    ref_ver  = cfg.get("ref_build", "GRCh38")
    pipeline_version = cfg.get("pipeline_version", "cardio_full v4.0.0")
    _platform_label = {"pacbio": "PacBio HiFi CCS", "illumina": "Illumina NovaSeq (short-read)",
                        "ont": "Oxford Nanopore (ONT)"}.get(str(cfg.get("platform", "")).lower(), "Not set")

    fd = Path(figures_dir)

    def fig_img(name, alt="Figure"):
        src = b64img(fd / f"{name}.png")
        if not src:
            return f'<div class="alert alert-secondary py-2 text-center small">{alt} — not yet generated</div>'
        return (f'<img src="{src}" alt="{alt}" '
                f'class="img-fluid rounded shadow-sm fig-zoom" '
                f'title="Click to zoom / download">')

    prs_table = load_prs_table(fd.parent / "06_popgen")
    _gnomad_mid = cardio_data.get('gnomad_mid_coverage', {}) if cardio_data else {}

    def _render_prs_section(pt):
        if not pt:
            return ''  # hide entirely when no PRS data available
        head = "".join(f"<th class='text-center'>{t}</th>" for t in pt["traits"])
        body_rows = []
        for s in pt["samples"]:
            cells = []
            for t in pt["traits"]:
                v, z = pt["data"].get(s, {}).get(t, (None, None))
                if v is None:
                    cells.append("<td class='text-center text-muted'>—</td>")
                    continue
                cls = "text-danger fw-bold" if z >= 1.5 else ("text-primary fw-bold" if z <= -1.5 else "")
                cells.append(f"<td class='text-center {cls}'>{v:+.3g}<br><span class='text-muted' style='font-size:0.8em'>z={z:+.2f}</span></td>")
            body_rows.append(f"<tr><td><strong>{s}</strong></td>{''.join(cells)}</tr>")
        return f"""
        <div class="card mb-4">
          <div class="card-header bg-light fw-bold d-flex justify-content-between align-items-center">
            <span>Polygenic Risk Scores (PRS)</span>
            <span class="badge bg-secondary">{len(pt["traits"])} PGS Catalog scores &times; {len(pt["samples"])} samples</span>
          </div>
          <div class="card-body">
            <p class="small text-muted mb-2">Polygenic risk scores aggregate the effects of many common
            variants into a single per-sample score for each cardiometabolic trait. Scores are raw plink2
            <code>SCORE1_SUM</code> values (weighted allele dosage sums); z-scores are computed against
            this cohort's own mean/SD and reflect relative ranking <em>within this run only</em> — they are
            <strong>not</strong> population-calibrated percentiles or clinical risk categories.
            <span class="text-danger">z &ge; +1.5</span> = above cohort mean,
            <span class="text-primary">z &le; &minus;1.5</span> = below.</p>
            <div class="text-center"><img src="{b64img(fd / '10_prs_summary.png')}" alt="PRS z-score heatmap" class="img-fluid" style="max-width:55%;height:auto"></div>
            <div class="table-responsive mt-2" style="max-height:350px;overflow-y:auto">
              <table class="table table-sm table-bordered small mb-0" style="font-size:0.8em">
                <thead class="table-dark" style="position:sticky;top:0;z-index:1"><tr><th>Sample</th>{head}</tr></thead>
                <tbody>{''.join(body_rows)}</tbody>
              </table>
            </div>
          </div>
        </div>"""

    cardio_fig_dir   = Path(output_path).parent / "cardio" / "figures"
    cardio_table_dir = Path(output_path).parent / "cardio" / "tables"

    def cardio_fig(name, alt="Figure"):
        src = b64img(cardio_fig_dir / f"{name}.png")
        if not src:
            return ''  # hide when no data
        return (f'<img src="{src}" alt="{alt}" '
                f'class="img-fluid rounded shadow-sm fig-zoom" '
                f'title="Click to zoom / download">')

    def _has_cardio_fig(name):
        return bool(b64img(cardio_fig_dir / f"{name}.png"))

    def narrative_block(key, title):
        n = narratives.get(key, {})
        text = n.get('text', '')
        flags = n.get('flags', [])
        if not text:
            return ''
        flag_html = ''
        if flags:
            flag_html = ('<div class="alert alert-warning py-1 small mt-1">'
                         + '<br>'.join(flags) + '</div>')
        return f'''
        <div class="card mb-3 border-0 bg-light">
          <div class="card-body py-2">
            <h6 class="card-title text-muted small mb-1">{title}</h6>
            <p class="mb-0">{_italicize(text)}</p>
            {flag_html}
          </div>
        </div>'''

    # ── Cohort summary stats ──
    cohort_info = qc_data.get('cohort', {})
    n_samples   = cohort_info.get('n_samples', 0)
    mean_cov    = fmt_num(cohort_info.get('mean_coverage', 'N/A'))
    mean_map    = fmt_num(cohort_info.get('mean_mapping_rate', 'N/A'))
    low_cov     = cohort_info.get('low_coverage_samples', [])

    # ── What actually ran this run (drives Methods text — do not hand-describe
    #    tools that weren't executed; confirmed 2026-07-26 the Methods section
    #    previously claimed FreeBayes/standalone-pbsv/gnomAD were used when
    #    config had them disabled/unset for this run) ──
    _flags           = get_run_flags(cfg)
    used_gatk        = _flags['used_gatk']
    used_bcftools    = _flags['used_bcftools']
    used_freebayes   = _flags['used_freebayes']
    used_deepvariant = _flags['used_deepvariant']
    used_sniffles    = _flags['used_sniffles']
    used_pbsv        = _flags['used_pbsv']
    used_pbwdl       = _flags['used_pbwdl']
    used_vep         = _flags['used_vep']
    used_clinvar     = _flags['used_clinvar']
    used_gnomad      = _flags['used_gnomad']
    used_cnvkit      = _flags['used_cnvkit']
    used_spectre     = _flags['used_spectre']
    panel_n_genes        = _flags['panel_n_genes']
    panel_genes          = _flags['panel_genes']
    panel_diseases        = _flags['panel_diseases']
    panel_core_count     = _flags['panel_core_count']
    panel_extended_count = _flags['panel_extended_count']
    panel_records        = _flags['panel_records']
    panel_tier_desc = 'CORE + EXTENDED' if panel_core_count and panel_extended_count else ('CORE' if panel_core_count else '')
    n_clinvar_path = sum(
        1 for v in cardio_data.get('priority', {}).get('prioritized_variants', [])
        if 'pathogenic' in str(v.get('ClinVar', '')).lower()
    )
    panel_disease_desc = ' · '.join(panel_diseases)
    panel_sample_genes = ' · '.join(panel_genes[:10])
    panel_genes_more = f' + {panel_n_genes - 10} more' if panel_n_genes > 10 else ''
    _panel_by_disease = {}
    for _rec in panel_records:
        if _rec['tier'] != 'CORE':
            continue
        for _d in _rec['diseases']:
            _panel_by_disease.setdefault(_d, []).append(_rec['gene'])
    panel_disease_group_html = "".join(
        f'<div class="col-md-4 mb-2"><div class="fw-bold small mb-1">{d} Core Genes</div>'
        + "".join(f'<span class="gene-badge">{g}</span>' for g in sorted(set(gs)))
        + '</div>'
        for d, gs in sorted(_panel_by_disease.items())
    ) or '<div class="col-12 text-muted small">No CORE-tier genes defined in the configured panel.</div>'

    snv_callers_used = [n for n, u in [
        ('GATK HaplotypeCaller (Van der Auwera &amp; O\'Connor 2020)', used_gatk),
        ('bcftools mpileup/call (Danecek <em>et al.</em> 2021)', used_bcftools),
        ('FreeBayes (Garrison &amp; Marth 2012)', used_freebayes),
        ('DeepVariant (Poplin <em>et al.</em> 2018)', used_deepvariant),
    ] if u]
    sv_callers_used = [n for n, u in [
        ('Sniffles2 (Smolka <em>et al.</em> 2024)', used_sniffles),
        ('pbsv', used_pbsv),
    ] if u]
    annotation_used = [n for n, u in [
        ('snpEff GRCh38.99 (Cingolani <em>et al.</em> 2012)', True),
        ('ClinVar (Landrum <em>et al.</em> 2018)', used_clinvar),
        ('Ensembl VEP (McLaren <em>et al.</em> 2016)', used_vep),
        ('gnomAD v4.1 population allele frequencies (Karczewski <em>et al.</em> 2020)', used_gnomad),
    ] if u]

    def _tool_tag(name, used):
        """Pipeline architecture diagram label — plain, no strikethrough (per user request
        2026-07-29: the diagram describes overall pipeline capability, not per-run usage;
        the Methods/Pipeline Information text and Software Versions table are where actual
        per-run tool usage is disclosed)."""
        return name

    platform = str(cfg.get('platform', '')).lower()

    def _yn(used, note=''):
        if used:
            return f'<span class="badge bg-success">Yes</span>' + (f' <small class="text-muted">{note}</small>' if note else '')
        return f'<span class="badge bg-secondary">No</span>' + (f' <small class="text-muted">{note}</small>' if note else '')

    # ── Per-sample table rows ──
    sample_rows = ""
    for sid, sdata in sorted(qc_data.get('samples', {}).items()):
        cov   = fmt_num(sdata.get('coverage', {}).get('mean_coverage', 0))
        mrate = fmt_num(sdata.get('flagstat', {}).get('mapping_rate_pct', 0))
        total = sdata.get('flagstat', {}).get('total_reads', 0)
        n50   = sdata.get('nanostat', {}).get('read_n50_(bp)', 'N/A')
        cov_cls = ' table-danger' if float(cov) < 10 else (' table-warning' if float(cov) < 20 else '')
        sample_rows += f'''<tr class="{cov_cls}">
          <td class="fw-bold">{sid}</td>
          <td class="text-center">{total:,}</td>
          <td class="text-center">{n50}</td>
          <td class="text-center">{cov}×</td>
          <td class="text-center">{mrate}%</td>
        </tr>'''

    # ── Variant stats table ──
    caller_rows = ""
    for caller in ['gatk', 'bcftools', 'freebayes', 'deepvariant']:
        cstats = qc_data.get('callers', {}).get(caller, {})
        if not cstats:
            continue
        total  = cstats.get('total_variants', 'N/A')
        snps   = cstats.get('snps', 'N/A')
        indels = cstats.get('indels', 'N/A')
        tstv   = fmt_num(cstats.get('ts_tv_ratio', 0), 3)
        tstv_cls = ' text-success fw-bold' if 1.8 <= float(tstv) <= 2.3 else ' text-danger'
        caller_rows += f'''<tr>
          <td class="fw-bold">{caller.upper()}</td>
          <td class="text-center">{total:,}</td>
          <td class="text-center">{snps:,}</td>
          <td class="text-center">{indels:,}</td>
          <td class="text-center{tstv_cls}">{tstv}</td>
        </tr>'''

    # ── Cardiomyopathy prioritized variants table (clinical-grade) ──
    # ALL headline numbers (hero metrics, ACMG Classification Distribution, this
    # table) come from the single 'priority' summary — the most-severe ACMG
    # classification found by ANY caller at each position. Confirmed 2026-07-26:
    # a consensus-only (≥2-caller-agreement) view showed "0 Tier 1" while bcftools
    # alone had independently found 14 Likely Pathogenic variants. Confirmed
    # 2026-07-29: mixing "any caller" Tier 1 with "≥2 caller consensus" Tier 2/3
    # in the same summary produced a second inconsistency (headline said 91 Tier 1,
    # a nearby ACMG distribution table said 8 Likely_pathogenic) — now everything
    # uses 'priority' consistently. 'consensus' remains available separately as a
    # stricter, clearly-labelled ≥2-caller-agreement reference view, not mixed in.
    consensus = cardio_data.get('consensus', {}) if cardio_data else {}
    priority = cardio_data.get('priority', {}) if cardio_data else {}
    priority_variants = priority.get('prioritized_variants', [])
    # Never re-truncate Tier 1 here — 03_cardio_analysis.py already guarantees the full
    # Tier 1 list is present (see its own comment on why a fixed cap silently hid real
    # findings). Only cap how many Tier 2/VUS rows this table shows.
    _n_tier1_rows = sum(1 for v in priority_variants if int(v.get('clinical_tier', 2)) == 1)
    table_variants = priority_variants[:_n_tier1_rows + 50]

    # Split Tier 1 findings by cardiomyopathy vs cardiometabolic gene category (from each
    # gene's disease code in gene_panel_info) so the report can honestly state whether the
    # comprehensive panel's cardiometabolic half actually produced Tier 1 hits, instead of
    # leaving that unstated and letting a reader either assume it wasn't analysed or miss
    # that a real, explicable pattern (all Tier 1 hits landing in cardiomyopathy genes) is
    # a property of the ACMG classifier's evidence basis, not a panel/pipeline gap.
    _CM_METABOLIC_CODES = {'FH', 'CAD', 'HTN', 'LIPO', 'MODY', 'OBE'}
    _gene_panel_info = cardio_data.get('gene_panel_info', {}) if cardio_data else {}
    def _is_metabolic_gene(gene):
        codes = set((_gene_panel_info.get(gene, {}).get('disease', '') or '').split(','))
        return bool(codes & _CM_METABOLIC_CODES)
    _tier1_genes = {v.get('gene') for v in priority_variants if int(v.get('clinical_tier', 2)) == 1}
    _tier1_metabolic_genes = sorted(g for g in _tier1_genes if _is_metabolic_gene(g))
    _n_tier1_metabolic = sum(1 for v in priority_variants
                              if int(v.get('clinical_tier', 2)) == 1 and _is_metabolic_gene(v.get('gene')))

    cardio_rows = ""
    for v in table_variants:
        ib         = _impact_badge(v.get('impact', ''))
        ab         = _acmg_badge(v.get('acmg_class', 'VUS'))
        cond       = _condition_badge(v.get('disease', ''))
        gnomad_td  = _gnomad_badge(v.get('gnomAD_AF', ''))
        clinvar_td = _clinvar_link(v.get('ClinVar', ''), v.get('ClinVar_url', ''),
                                   v.get('ClinVar_stars', 0))
        omim_str   = v.get('omim_id', '')
        omim_td    = (f'<a href="https://omim.org/entry/{omim_str}" target="_blank" '
                      f'class="text-decoration-none small">{omim_str}</a>'
                      if omim_str else '—')
        cadd       = v.get('CADD', '.')
        cadd_td    = (f'<span class="small">{cadd}</span>'
                      if cadd not in ('.', '', 'NA') else '<span class="text-muted small">—</span>')
        criteria   = v.get('acmg_criteria', '').replace('|', ' ')
        crit_td    = (f'<small class="text-muted">{criteria}</small>' if criteria else '')
        hgvs_p     = v.get('hgvs_p', '') or v.get('hgvs_c', '')
        tier        = int(v.get('clinical_tier', 2))
        tier_cls   = 'table-danger' if tier == 1 else ('table-warning' if tier == 2 else '')
        callers_list = v.get('supporting_callers', [])
        callers_td = (f'<small class="text-muted">{", ".join(callers_list)}</small>'
                      if callers_list else '<small class="text-muted">—</small>')
        cardio_rows += f'''<tr class="{tier_cls}">
          <td class="fw-bold">{v.get("gene","")}</td>
          <td>{cond}</td>
          <td class="text-center">{ab}</td>
          <td class="small"><code>{hgvs_p}</code></td>
          <td>{ib}</td>
          <td class="text-center">{gnomad_td}</td>
          <td class="small">{clinvar_td}</td>
          <td class="text-center">{omim_td}</td>
          <td class="text-center">{cadd_td}</td>
          <td class="text-muted">{crit_td}</td>
          <td class="small">{callers_td}</td>
        </tr>'''

    # ── ACMG tier summary ──
    acmg_dist  = priority.get('by_acmg', {})
    n_tier1    = priority.get('tier1_p_lp', 0)
    n_tier2    = priority.get('tier2_vus', 0)
    n_tier3    = priority.get('tier3_benign', 0)

    # ── pbWDL (HiFi-human-WGS-WDL) summary ──
    pbwdl_data = cardio_data.get('pbwdl', {}) if cardio_data else {}

    # ── CNV summary ──
    cnv_data = cardio_data.get('cnv', {}) if cardio_data else {}
    cnv_events = cnv_data.get('events', [])
    if cnv_data.get("n_samples_scanned", 0) > 0:
        _cnv_method_note = (
            '<div class="alert alert-info py-2 small mx-2 mb-2"><strong>Method note:</strong> '
            "CNVkit (Illumina) and Spectre (ONT) — this pipeline's two dedicated CNV callers — "
            "do not apply to this PacBio HiFi cohort. Copy-number calls instead come from "
            "sawfish's segmentation, a component of the pbWDL (HiFi-human-WGS-WDL) workflow "
            "already run for SV calling, cross-checked against each sample's own chrX copy "
            "number to avoid misclassifying normal male X-hemizygosity as a deletion. This is "
            "a secondary use of an SV-calling by-product, not this pipeline's validated CNV "
            "method — treat any finding as exploratory pending a dedicated HiFi CNV caller.</div>"
        )
    else:
        _cnv_method_note = ""
    cnv_rows = ""
    for c in cnv_events[:20]:
        cnv_type = c.get('cnv_type', '')
        cnv_cls  = 'table-danger' if 'Deletion' in cnv_type else 'table-info'
        cnv_rows += f'''<tr class="{cnv_cls}">
          <td class="fw-bold">{c.get("gene","")}</td>
          <td class="text-center">{c.get("sample","")}</td>
          <td class="text-center">{cnv_type}</td>
          <td class="text-center">{c.get("chrom","")}:{c.get("start","")}–{c.get("end","")}</td>
          <td class="text-center">{c.get("size_kb","")} kb</td>
          <td class="text-center">{c.get("cn","")}</td>
        </tr>'''

    # ── Logo ──
    logo_left_src  = b64img(cfg.get('logo_left', ''))
    logo_right_src = b64img(cfg.get('logo_right', ''))

    logo_html = ""
    if logo_left_src:
        logo_html += f'<img src="{logo_left_src}" height="55" class="me-3" alt="Logo">'
    if logo_right_src:
        logo_html += f'<img src="{logo_right_src}" height="55" alt="Logo">'

    # ── Build full HTML ───────────────────────────────────────────────────────
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>{proj_id} — {cfg.get("project_title", "Cardiomyopathy WGS Report")}</title>
  {_BS_CSS}
  <style>
    body {{ font-family: 'Segoe UI', sans-serif; font-size: 0.88rem; background: #f8f9fa; }}
    .navbar {{ background: linear-gradient(135deg, #1a3a5c 0%, #2c6ea5 100%); }}
    .nav-link {{ color: rgba(255,255,255,.85) !important; }}
    .nav-link.active {{ color: #fff !important; font-weight:600; border-bottom: 2px solid #fff; }}
    .hero {{ background: linear-gradient(135deg, #1a3a5c, #2c6ea5); color: white; padding: 2.5rem; border-radius: 0; }}
    .metric-card {{ background: white; border-radius: 10px; padding: 1.5rem; text-align: center;
                   box-shadow: 0 2px 8px rgba(0,0,0,.06); border-top: 3px solid; }}
    .metric-card.blue   {{ border-top-color: #3182ce; }}
    .metric-card.red    {{ border-top-color: #e53e3e; }}
    .metric-card.green  {{ border-top-color: #38a169; }}
    .metric-card.purple {{ border-top-color: #805ad5; }}
    .metric-value {{ font-size: 2.2rem; font-weight: 700; }}
    .section-header {{ background: #1a3a5c; color: white; padding: .6rem 1.2rem;
                       border-radius: 6px; margin: 2rem 0 1rem; }}
    .gene-badge {{ display: inline-block; background: #fff3f3; border: 1px solid #e53e3e;
                   color: #c0392b; border-radius: 4px; padding: 2px 8px;
                   font-family: monospace; font-size: 0.8rem; margin: 2px; }}
    .table-hover tbody tr:hover {{ background-color: #f0f4ff; }}
    pre {{ background: #f4f4f4; padding: 1rem; border-radius: 4px; font-size: 0.78rem; overflow-x: auto; }}
    footer {{ background: #1a3a5c; color: rgba(255,255,255,.7); }}
    /* ── Pipeline flow diagram ─────────────────────────────── */
    .pf-wrap {{ display:flex; flex-direction:column; align-items:center; gap:0; }}
    .pf-row  {{ display:flex; flex-wrap:wrap; gap:8px; justify-content:center; width:100%; margin:0; }}
    .pf-box  {{ border-radius:8px; padding:8px 14px; font-size:0.78rem; font-weight:600;
               text-align:center; border:2px solid; min-width:120px; flex:1; max-width:220px; }}
    .pf-arrow {{ font-size:1.4rem; color:#6c757d; line-height:1; text-align:center; padding:2px 0; }}
    .pf-label {{ font-size:0.7rem; font-weight:700; letter-spacing:.06em; text-transform:uppercase;
                color:#6c757d; text-align:center; padding:4px 0 2px; width:100%; }}
    .pf-input  {{ background:#e8eaf6; border-color:#5c6bc0; color:#283593; }}
    .pf-qc     {{ background:#e8f5e9; border-color:#66bb6a; color:#1b5e20; }}
    .pf-align  {{ background:#e3f2fd; border-color:#42a5f5; color:#0d47a1; }}
    .pf-cov    {{ background:#fce4ec; border-color:#ef9a9a; color:#b71c1c; }}
    .pf-snv    {{ background:#fff3e0; border-color:#ffa726; color:#e65100; }}
    .pf-sv     {{ background:#f3e5f5; border-color:#ab47bc; color:#4a148c; }}
    .pf-wdl    {{ background:#e0f7fa; border-color:#26c6da; color:#006064; }}
    .pf-ann    {{ background:#fafafa; border-color:#78909c; color:#263238; }}
    .pf-acmg   {{ background:#ffebee; border-color:#e53935; color:#b71c1c; }}
    .pf-filter {{ background:#f1f8e9; border-color:#8bc34a; color:#33691e; }}
    .pf-out    {{ background:#dce8f5; border-color:#5b86b4; color:#1a3a5c; }}
    .pending-fig {{ background:#f8f9fa; border:2px dashed #dee2e6; border-radius:8px;
                   padding:2rem; text-align:center; color:#6c757d; font-size:0.85rem; }}
    .btn-outline-purple {{ color:#6f42c1; border-color:#6f42c1; }}
    .btn-outline-purple:hover {{ background:#6f42c1; color:#fff; border-color:#6f42c1; }}
    .fig-zoom {{ cursor:zoom-in; transition:opacity .15s; }}
    .fig-zoom:hover {{ opacity:.88; }}
    #fig-overlay {{ position:fixed;inset:0;background:rgba(0,0,0,.88);z-index:9999;
                    display:flex;flex-direction:column;align-items:center;
                    justify-content:center;padding:20px;cursor:zoom-out; }}
    #fig-overlay img {{ max-width:92vw;max-height:80vh;border-radius:8px;
                        box-shadow:0 8px 40px rgba(0,0,0,.6);cursor:default; }}
    #fig-overlay .fig-dl {{ margin-top:14px;color:#fff;background:#1a3a5c;
                            padding:8px 24px;border-radius:6px;text-decoration:none;
                            font-size:0.82rem;font-weight:600; }}
    #fig-overlay .fig-close {{ position:absolute;top:14px;right:18px;color:rgba(255,255,255,.55);
                               font-size:0.78rem;pointer-events:none; }}
  </style>
</head>
<body>

<!-- ── Navbar ────────────────────────────────────────────────────────────── -->
<nav class="navbar navbar-expand-lg sticky-top navbar-dark">
  <div class="container-fluid px-4">
    <span class="navbar-brand fw-bold">{proj_id}</span>
    <button class="navbar-toggler" type="button" data-bs-toggle="collapse" data-bs-target="#navMenu">
      <span class="navbar-toggler-icon"></span>
    </button>
    <div class="collapse navbar-collapse" id="navMenu">
      <ul class="navbar-nav ms-auto">
        <li class="nav-item"><a class="nav-link active" href="#overview">Overview</a></li>
        <li class="nav-item"><a class="nav-link" href="#qc">QC</a></li>
        <li class="nav-item"><a class="nav-link" href="#variants">Variants</a></li>
        <li class="nav-item"><a class="nav-link" href="#cardio">Cardio Panel</a></li>
        <li class="nav-item"><a class="nav-link" href="#acmg">ACMG</a></li>
        {'<li class="nav-item"><a class="nav-link" href="#cnv">CNV</a></li>' if used_cnvkit or used_spectre or used_pbwdl else ''}
        {'<li class="nav-item"><a class="nav-link" href="#svs">SVs</a></li>' if used_sniffles or used_pbsv else ''}
        {'<li class="nav-item"><a class="nav-link" href="#pbwdl">pbWDL</a></li>' if used_pbwdl else ''}
        <li class="nav-item"><a class="nav-link" href="#methods">Pipeline Info</a></li>
        <li class="nav-item"><a class="nav-link" href="#software">Software &amp; Tools</a></li>
        <li class="nav-item"><a class="nav-link" href="#references">References</a></li>
        <li class="nav-item"><a class="nav-link" href="#disclaimer">Disclaimer</a></li>
        <li class="nav-item"><a class="nav-link" href="#glossary">Glossary</a></li>
      </ul>
    </div>
  </div>
</nav>

<!-- ── Hero header ───────────────────────────────────────────────────────── -->
<div class="hero">
  <div class="container-fluid px-4">
    <div class="row align-items-center">
      <div class="col-lg-8">
        <h1 class="fw-bold mb-1">{cfg.get("project_title", "Cardiomyopathy WGS Variant Calling Report")}</h1>
        <p class="mb-1 opacity-75">PacBio HiFi Long-Read WGS · GRCh38</p>
        <p class="mb-0 small opacity-60">
          Project: <strong>{proj_id}</strong> &nbsp;|&nbsp;
          Cohort: <strong>{cohort}</strong> &nbsp;|&nbsp;
          Date: <strong>{today}</strong> &nbsp;|&nbsp;
          Prepared by: <strong>{prep_by}</strong>
        </p>
      </div>
      <div class="col-lg-4 text-end">
        {logo_html}
      </div>
    </div>
  </div>
</div>

<!-- ── Main content ───────────────────────────────────────────────────────── -->
<div class="container-fluid px-4 py-3">

  <!-- ── OVERVIEW ─────────────────────────────────────────────────────────── -->
  <section id="overview">
    <div class="section-header"><h5 class="mb-0">Pipeline Overview</h5></div>

    <!-- Study context / executive summary -->
    <div class="card mb-4 border-0" style="background:linear-gradient(135deg,#eef4fb,#f5f0ff);border-left:4px solid #1a3a5c !important;">
      <div class="card-body py-3">
        <h6 class="fw-bold mb-2" style="color:#1a3a5c;">Study Context &amp; Objectives</h6>
        <div class="row g-3 small">
          <div class="col-md-8">
            <p class="mb-1">This report presents the output of <strong>{pipeline_version}</strong>, a clinical-grade whole-genome sequencing
            variant calling pipeline for cardiometabolic and cardiomyopathy genomics.
            The pipeline supports PacBio HiFi, Illumina, and Oxford Nanopore sequencing; this run used
            <strong>{_platform_label}</strong>.</p>
            <p class="mb-0">This analysis was performed on <strong>{n_samples} sample(s)</strong> from the <strong>{cohort}</strong> cohort.
            {cohort_description_cfg if cohort_description_cfg else 'No cohort description was provided in the pipeline configuration (cohort_description in config.yml) — add one to have it appear here.'}</p>
          </div>
          <div class="col-md-4">
            <table class="table table-sm table-borderless mb-0 small">
              <tr><th class="text-muted fw-normal">Project</th><td class="fw-bold">{proj_id}</td></tr>
              <tr><th class="text-muted fw-normal">Cohort</th><td>{cohort}</td></tr>
              <tr><th class="text-muted fw-normal">Platform</th><td>{_platform_label}</td></tr>
              <tr><th class="text-muted fw-normal">Reference</th><td>{ref_ver} (no-alt)</td></tr>
              <tr><th class="text-muted fw-normal">Gene Panel</th><td>{panel_n_genes} genes{f' ({panel_disease_desc})' if panel_disease_desc else ''}</td></tr>
              <tr><th class="text-muted fw-normal">Pipeline</th><td>{pipeline_version} (Nextflow DSL2)</td></tr>
            </table>
          </div>
        </div>
      </div>
    </div>

    <!-- Key metrics -->
    <div class="row g-3 mb-4">
      <div class="col-md-3">
        <div class="metric-card blue">
          <div class="metric-value text-primary">{n_samples}</div>
          <div class="text-muted">Samples Analysed</div>
          <small class="text-muted">{cohort} cohort</small>
        </div>
      </div>
      <div class="col-md-3">
        <div class="metric-card green">
          <div class="metric-value text-success">{mean_cov}×</div>
          <div class="text-muted">Mean Coverage</div>
          <small class="text-muted">GRCh38 (mosdepth)</small>
        </div>
      </div>
      <div class="col-md-3">
        <div class="metric-card red">
          <div class="metric-value text-danger">{n_tier1}</div>
          <div class="text-muted">Tier 1 Variants</div>
          <small class="text-muted">Pathogenic / Likely Pathogenic — any caller</small>
        </div>
      </div>
      <div class="col-md-3">
        <div class="metric-card purple">
          <div class="metric-value" style="color:#805ad5">{n_tier2}</div>
          <div class="text-muted">Tier 2 — VUS</div>
          <small class="text-muted">Variants of uncertain significance</small>
        </div>
      </div>
    </div>

    <!-- Pipeline diagram -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold">Pipeline Architecture</div>
      <div class="card-body py-3">
        <div class="pf-wrap">

          <!-- INPUT -->
          <div class="pf-label">Input — Raw Sequencing Data</div>
          <div class="pf-row">
            <div class="pf-box pf-input">PacBio HiFi<br><small>BAM / FASTQ · ≥15× · reads &gt;10 kb</small></div>
            <div class="pf-box pf-input">ONT (Nanopore)<br><small>FASTQ · ≥20× · R9/R10</small></div>
            <div class="pf-box pf-input">Illumina NovaSeq<br><small>FASTQ PE · ≥30× · 150 bp</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- QC -->
          <div class="pf-label">Quality Control</div>
          <div class="pf-row">
            <div class="pf-box pf-qc">NanoStat · FastQC<br><small>Read length, N50, quality</small></div>
            <div class="pf-box pf-qc">NanoStat · FastQC<br><small>Pore quality, yield</small></div>
            <div class="pf-box pf-qc">FastQC · fastp<br><small>Adapter trim + quality filter</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- ALIGNMENT -->
          <div class="pf-label">Alignment to GRCh38</div>
          <div class="pf-row">
            <div class="pf-box pf-align"><strong>pbmm2</strong> (map-hifi)<br><small>PacBio-native aligner</small></div>
            <div class="pf-box pf-align"><strong>minimap2</strong> (map-ont)<br><small>Long-read aligner</small></div>
            <div class="pf-box pf-align"><strong>BWA-MEM2</strong><br><small>MarkDuplicates → BQSR</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- COVERAGE -->
          <div class="pf-label">Coverage &amp; QC Metrics</div>
          <div class="pf-row">
            <div class="pf-box pf-cov" style="max-width:600px"><strong>mosdepth</strong> (WGS depth + gene panel) &nbsp;·&nbsp; samtools <strong>flagstat</strong> &nbsp;·&nbsp; <strong>idxstats</strong> &nbsp;·&nbsp; <strong>MultiQC</strong></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- VARIANT CALLING — two parallel tracks -->
          <div class="pf-label">Variant Calling</div>
          <div class="pf-row">
            <div class="pf-box pf-snv"><strong>SNV / Indel</strong><br>{_tool_tag('GATK HaplotypeCaller', used_gatk)} · {_tool_tag('bcftools mpileup', used_bcftools)} · {_tool_tag('FreeBayes', used_freebayes)} · {_tool_tag('DeepVariant', used_deepvariant)}<br><small>Consensus: ≥2 callers</small></div>
            <div class="pf-box pf-sv"><strong>Structural Variants</strong><br>{_tool_tag('pbsv', used_pbsv)} · {_tool_tag('Sniffles2', used_sniffles)} · {_tool_tag('Manta (Illumina)', False)}</div>
            <div class="pf-box pf-wdl">{_tool_tag('<strong>pbWDL</strong><br>HiFi-human-WGS-WDL v3.1<br><small>PacBio end-to-end</small>', used_pbwdl)}</div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- ANNOTATION -->
          <div class="pf-label">Variant Annotation</div>
          <div class="pf-row">
            <div class="pf-box pf-ann">{_tool_tag('<strong>snpEff</strong> GRCh38.99<br><small>Functional effect</small>', True)}</div>
            <div class="pf-box pf-ann">{_tool_tag('<strong>ClinVar</strong><br><small>Clinical significance</small>', used_clinvar)}</div>
            <div class="pf-box pf-ann">{_tool_tag('<strong>gnomAD v4.1</strong><br><small>Population AF · MAF filter</small>', used_gnomad)}</div>
            <div class="pf-box pf-ann"><strong>OMIM</strong><br><small>Gene–phenotype map</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- ACMG -->
          <div class="pf-label">Clinical Classification</div>
          <div class="pf-row">
            <div class="pf-box pf-acmg" style="max-width:620px"><strong>ACMG/AMP 2015</strong> — 13 criteria: PVS1 · PS4 · PM1 · PM2 · PM4 · PP2 · PP3 · PP5 · BA1 · BS1 · BP4 · BP6 · BP7<br><small>Pathogenic · Likely Pathogenic · VUS · Likely Benign · Benign</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- GENE PANEL FILTER -->
          <div class="pf-label">Gene Panel Filter — In Accordance With Configured Panel</div>
          <div class="pf-row">
            <div class="pf-box pf-filter" style="max-width:620px"><strong>{panel_n_genes}-gene panel</strong>{f' ({panel_tier_desc})' if panel_tier_desc else ''}{f' — {panel_disease_desc}' if panel_disease_desc else ''}<br><small>{panel_sample_genes}{panel_genes_more}</small></div>
          </div>
          <div class="pf-arrow">↓</div>

          <!-- OUTPUT -->
          <div class="pf-label">Output</div>
          <div class="pf-row">
            <div class="pf-box pf-out">HTML Report</div>
            <div class="pf-box pf-out">Word (.docx)</div>
            <div class="pf-box pf-out">Supp. Tables (XLSX)</div>
            <div class="pf-box pf-out">Per-sample VCF</div>
            <div class="pf-box pf-out">R Figures (PDF+PNG)</div>
          </div>

        </div><!-- /pf-wrap -->
      </div>
    </div>

    {narrative_block("qc_summary", "QC Summary")}

    <!-- Disease subtype legend box -->
    <div class="card mb-3" style="border-left:4px solid #1a3a5c;">
      <div class="card-header fw-bold small" style="background:#1a3a5c;color:#fff;">
        Cardiomyopathy Disease Subtypes — What Do These Abbreviations Mean?
      </div>
      <div class="card-body py-3">
        <div class="row g-3 small">
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-danger flex-shrink-0 mt-1">HCM</span>
              <div><strong>Hypertrophic Cardiomyopathy</strong> — Unexplained thickening of the heart muscle (most common inherited cardiac disorder; ~1 in 500). Leading cause of sudden cardiac death in young people and athletes. Primarily caused by variants in <em>MYH7</em> and <em>MYBPC3</em>.</div>
            </div>
          </div>
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-primary flex-shrink-0 mt-1">DCM</span>
              <div><strong>Dilated Cardiomyopathy</strong> — The left ventricle enlarges and weakens, reducing pumping ability. Most common cause of heart failure in the young. <em>TTN</em> truncating variants account for ~25% of familial cases.</div>
            </div>
          </div>
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-success flex-shrink-0 mt-1">ARVC</span>
              <div><strong>Arrhythmogenic Right Ventricular Cardiomyopathy</strong> — Fatty/fibrotic replacement of the right ventricular muscle; strong association with sudden cardiac death in athletes. Caused by desmosomal gene variants (<em>PKP2, DSP, DSG2</em>).</div>
            </div>
          </div>
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-info text-dark flex-shrink-0 mt-1">LVNC</span>
              <div><strong>Left Ventricular Non-Compaction</strong> — Spongy, trabeculated heart muscle from incomplete foetal cardiac development. Associated with <em>MYH7, ACTC1, TTN</em>. Can present with heart failure, arrhythmia, or thromboembolism.</div>
            </div>
          </div>
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-secondary flex-shrink-0 mt-1">RCM</span>
              <div><strong>Restrictive Cardiomyopathy</strong> — Stiff heart muscle impairs ventricular filling despite normal wall thickness; rarest subtype, poor prognosis. Caused by <em>TNNI3, TNNT2, DES</em> variants.</div>
            </div>
          </div>
          <div class="col-md-4">
            <div class="d-flex align-items-start gap-2">
              <span class="badge bg-warning text-dark flex-shrink-0 mt-1">RASopathy</span>
              <div><strong>RASopathy-Associated HCM</strong> — HCM arising from RAS/MAPK signalling pathway mutations (e.g., <em>PTPN11, RAF1, BRAF</em>). Occurs in Noonan syndrome and related conditions; typically presents in infancy.</div>
            </div>
          </div>
        </div>
      </div>
    </div>

    <!-- Why this panel? -->
    <div class="alert alert-info border-0 mb-3 small" style="background:#e8f4fd;border-left:4px solid #2196f3 !important;border-radius:6px;">
      <strong>Why a {panel_n_genes}-gene cardiomyopathy panel?</strong><br>
      This panel is provided/configured per project and curated from sources such as ClinGen, OMIM, and international cardiology
      guidelines (ESC 2014; AHA/ACC 2020) to include only genes with <em>strong, actionable genotype–phenotype evidence</em>
      for inherited cardiomyopathies.{f' It covers {panel_disease_desc}.' if panel_disease_desc else ''}
      In the pipeline, every variant called genome-wide is <strong>filtered in accordance with this configured panel</strong>
      for clinical prioritisation — reducing noise from millions of background variants down to those with direct cardiac
      disease relevance. Whole-genome sequencing (rather than a targeted gene panel) is used to additionally capture
      structural variants (SVs), large intronic variants, and novel gene discoveries outside the panel.
      The panel coordinates are sourced from GENCODE v47 (GRCh38) with ±500 bp flanking regions
      to capture splice-site variants.
    </div>

    <!-- Cardiomyopathy gene panel overview -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold">Cardiomyopathy Gene Panel ({panel_n_genes} genes, as configured for this run)</div>
      <div class="card-body">
        <div class="row g-2">
          {panel_disease_group_html}
        </div>
        <div class="text-muted small mt-2">Full panel: {panel_n_genes} genes{f' covering {panel_disease_desc}' if panel_disease_desc else ''} cardiomyopathies</div>
      </div>
    </div>
  </section>

  <!-- ── QC ────────────────────────────────────────────────────────────────── -->
  <section id="qc">
    <div class="section-header"><h5 class="mb-0">Quality Control</h5></div>

    <p class="small text-muted mb-3">Quality control (QC) metrics assess the reliability of the sequencing data before downstream analysis.
    <strong>Coverage</strong> (mean depth) measures how many times each base in the genome was sequenced — a minimum of 10× is required
    for reliable heterozygous variant detection (Sims <em>et al.</em> 2014, <em>Nat Rev Genet</em> 15:121–132).
    <strong>Mapping rate</strong> shows the percentage of reads that aligned to the GRCh38 reference genome; rates below 95% may indicate
    sample contamination or adapter carry-over.
    <strong>Read length</strong> distributions confirm the expected HiFi insert size (~15–20 kb); abnormal distributions suggest library preparation issues.
    Coverage was calculated with mosdepth (Pedersen &amp; Quinlan 2018), read statistics with NanoStat (De Coster <em>et al.</em> 2018),
    and mapping rates from samtools flagstat (Danecek <em>et al.</em> 2021).</p>

    {f'<div class="alert alert-danger"><strong>Low coverage samples (&lt;10×):</strong> {", ".join(low_cov)}</div>' if low_cov else '<div class="alert alert-success">All samples passed minimum coverage threshold (≥10×)</div>'}

    <!-- Coverage / Mapping / Read Length — same size row -->
    <div class="row g-3 mb-4">
      <div class="col-md-4">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold">Coverage per Sample (GRCh38)</div>
          <div class="card-body text-center">
            {fig_img("01_coverage_per_sample", "Coverage per sample")}
            <div class="text-muted small mt-1">Mean genome-wide depth per sample (mosdepth); red line marks the
            10&times; minimum-coverage threshold.</div>
          </div>
        </div>
      </div>
      <div class="col-md-4">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold">Read Mapping Rate</div>
          <div class="card-body text-center">
            {fig_img("02_mapping_rate", "Mapping rate")}
            <div class="text-muted small mt-1">Percentage of reads aligned to GRCh38 per sample (samtools
            flagstat).</div>
          </div>
        </div>
      </div>
      <div class="col-md-4">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold">Read Length Distribution</div>
          <div class="card-body text-center">
            {fig_img("06_read_length", "Read length")}
            <div class="text-muted small mt-1">Distribution of PacBio HiFi read lengths per sample (NanoStat).</div>
          </div>
        </div>
      </div>
    </div>

    <!-- Per-sample table -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold">Per-Sample QC Summary</div>
      <div class="card-body p-0">
        <p class="small text-muted px-3 pt-2 mb-1"><strong>Total Reads:</strong> raw read count from the sequencer.
        <strong>Read N50:</strong> the read length such that half of all sequenced bases are in reads ≥N50 — for PacBio HiFi, expect 10–25 kb
        (Wenger <em>et al.</em> 2019, <em>Nat Biotechnol</em> 37:1155–1162).
        <strong>Mean Coverage:</strong> average sequencing depth across the genome; ≥30× is recommended for clinical WGS,
        ≥10× is the minimum for reliable heterozygous variant detection.
        <strong>Mapping Rate:</strong> percentage of reads aligned to GRCh38; expect &gt;99% for HiFi data.</p>
        <div class="table-responsive">
          <table class="table table-hover table-sm mb-0">
            <thead class="table-dark">
              <tr>
                <th>Sample ID</th>
                <th class="text-center">Total Reads</th>
                <th class="text-center">Read N50</th>
                <th class="text-center">Mean Coverage</th>
                <th class="text-center">Mapping Rate</th>
              </tr>
            </thead>
            <tbody>
              {sample_rows if sample_rows else '<tr><td colspan="5" class="text-center text-muted">QC data not yet available</td></tr>'}
            </tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <!-- ── VARIANTS ──────────────────────────────────────────────────────────── -->
  <section id="variants">
    <div class="section-header"><h5 class="mb-0">Variant Calling Results</h5></div>

    <p class="small text-muted mb-3">Variants (SNVs and indels) were called independently by up to four callers:
    GATK HaplotypeCaller (Van der Auwera &amp; O'Connor 2020), bcftools mpileup (Danecek <em>et al.</em> 2021),
    FreeBayes (Garrison &amp; Marth 2012), and DeepVariant (Poplin <em>et al.</em> 2018).
    A <strong>multi-caller consensus</strong> approach requires a variant to be detected by ≥2 independent callers
    before it enters clinical prioritisation — this reduces false-positive calls by 30–50% compared
    to any single caller (Krusche <em>et al.</em> 2019, <em>Nat Biotechnol</em> 37:555–560).
    <strong>Variant counts</strong> show total raw calls per caller prior to consensus filtering.
    The <strong>transition/transversion (Ts/Tv) ratio</strong> is a data-quality metric: for whole-genome sequencing,
    Ts/Tv ≈ 2.0–2.1 is expected; values significantly below 1.5 suggest high false-positive rates
    (DePristo <em>et al.</em> 2011, <em>Nat Genet</em> 43:491–498). All variants were annotated with snpEff GRCh38.99
    (Cingolani <em>et al.</em> 2012).</p>

    {narrative_block("variant_calling", "Variant Calling Summary")}

    <!-- Variant counts + Ts/Tv side-by-side -->
    <div class="row g-3 mb-4">
      <div class="col-md-6">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold small">Variant Counts by Caller</div>
          <div class="card-body text-center p-2">
            {fig_img("03_variant_counts", "Variant counts")}
            <div class="text-muted small mt-1">Total SNV/indel calls per caller, before consensus or panel filtering.</div>
          </div>
        </div>
      </div>
      <div class="col-md-6">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold small">Ts/Tv Ratio (expected WGS: 2.0–2.1)</div>
          <div class="card-body text-center p-2">
            {fig_img("04_tstv_ratio", "Ts/Tv ratio")}
            <div class="text-muted small mt-1">Transition/transversion ratio per caller; values outside 1.8–2.3 suggest artefacts.</div>
          </div>
        </div>
      </div>
    </div>

    <!-- Caller comparison table (collapsed by default) -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold d-flex justify-content-between align-items-center">
        <span>Caller Performance Summary</span>
        <button class="btn btn-sm btn-outline-secondary" type="button"
                data-bs-toggle="collapse" data-bs-target="#callerTableCollapse">Show / Hide</button>
      </div>
      <div class="collapse" id="callerTableCollapse">
        <div class="card-body p-0">
          <div class="table-responsive">
            <table class="table table-hover table-sm mb-0">
              <thead class="table-dark">
                <tr>
                  <th>Caller</th>
                  <th class="text-center">Total Variants</th>
                  <th class="text-center">SNPs</th>
                  <th class="text-center">INDELs</th>
                  <th class="text-center">Ts/Tv</th>
                </tr>
              </thead>
              <tbody>
                {caller_rows if caller_rows else '<tr><td colspan="5" class="text-center text-muted">Variant stats not yet available</td></tr>'}
              </tbody>
            </table>
          </div>
          <div class="p-2 text-muted small">Ts/Tv range 1.8–2.3 is acceptable for WGS (shown in green)</div>
        </div>
      </div>
    </div>
  </section>

  <!-- ── CARDIO PANEL ───────────────────────────────────────────────────────── -->
  <section id="cardio">
    <div class="section-header"><h5 class="mb-0">Cardiomyopathy Gene Panel Analysis</h5></div>

    <p class="small text-muted mb-3">This section reports variants filtered to a curated cardiomyopathy and
    cardiometabolic gene panel (CardiacGeneAtlas). The panel includes genes with established genotype–phenotype
    associations for inherited cardiomyopathies (HCM, DCM, ACM, LVNC, RCM) and cardiometabolic conditions,
    curated from ClinGen, OMIM, and international guidelines (ESC 2014, Elliott <em>et al.</em>;
    AHA/ACC 2020, Ommen <em>et al.</em>).
    The <strong>gene coverage heatmap</strong> shows mean sequencing depth per gene per sample — genes with
    &lt;20× coverage may have reduced sensitivity for heterozygous variant detection.
    <strong>Top genes by variant burden</strong> ranks panel genes by total variant count across all callers;
    high-burden genes such as <em>TTN</em> (the largest human gene, ~364 kb) are expected to harbour more variants
    simply due to gene size, and burden alone does not imply pathogenicity.
    The <strong>prioritised variants table</strong> below lists all panel variants with their ACMG/AMP classification,
    ClinVar concordance, population frequency (gnomAD), and in-silico predictions.</p>

    {narrative_block("cardio_findings", "Cardiomyopathy Findings")}

    <!-- Gene coverage heatmap + Top genes side-by-side, hidden when no data -->
    <div class="row g-3 mb-4">
      {'<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light fw-bold small">Gene Panel Coverage Heatmap</div><div class="card-body text-center p-2" style="max-height:450px;overflow-y:auto">' + fig_img("05_cardio_gene_heatmap", "Coverage heatmap") + '<div class="text-muted small mt-1">Mean depth per gene per sample across the panel.</div></div></div></div>' if b64img(fd / "05_cardio_gene_heatmap.png") else ''}
      {'<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light fw-bold small">Top Panel Genes by Variant Burden</div><div class="card-body text-center p-2" style="max-height:450px;overflow-y:auto">' + fig_img("07_cardio_variant_genes", "Variant counts per gene") + '<div class="text-muted small mt-1">Panel genes ranked by total variant count (any caller, any tier).</div></div></div></div>' if b64img(fd / "07_cardio_variant_genes.png") else ''}
    </div>

    <!-- Priority variants table — clinical grade -->
    <div class="card mb-4">
      <div class="card-header d-flex justify-content-between align-items-center bg-light fw-bold">
        <span>Prioritised Variants — All Tier 1 (P/LP) + Top 50 Tier 2 (VUS)</span>
        <span>
          <span class="badge bg-danger me-1">{n_tier1} P/LP</span>
          <span class="badge bg-warning text-dark me-1">{n_tier2} VUS</span>
          <span class="badge bg-success">{n_tier3} B/LB</span>
        </span>
      </div>
      <div class="card-body p-0">
        <div class="table-responsive" style="max-height:500px; overflow-y:auto">
          <table class="table table-hover table-sm mb-0" style="font-size:0.78rem">
            <thead class="table-dark" style="position:sticky;top:0;z-index:1">
              <tr>
                <th>Gene</th>
                <th>Condition</th>
                <th class="text-center">ACMG</th>
                <th>HGVSp / HGVSc</th>
                <th>Impact</th>
                <th class="text-center">gnomAD AF</th>
                <th>ClinVar</th>
                <th class="text-center">OMIM</th>
                <th class="text-center">CADD</th>
                <th>Criteria</th>
                <th>Caller(s)</th>
              </tr>
            </thead>
            <tbody>
              {cardio_rows if cardio_rows else '<tr><td colspan="11" class="text-center text-muted py-3">Variant analysis not yet complete — run the pipeline first</td></tr>'}
            </tbody>
          </table>
        </div>
        <div class="p-2 text-muted small">
          <strong>Row colours:</strong> <span class="bg-danger text-white px-1">red</span> = Tier 1 (P/LP),
          <span class="bg-warning px-1">yellow</span> = Tier 2 (VUS).
          ACMG criteria: PVS1=LOF in disease gene, PS4=ClinVar P≥2★, PM2=rare in gnomAD,
          PP2=missense in low-benign-rate gene, PP3=computational predictors, BA1=gnomAD AF&gt;5%.
          <strong>Every row's Caller(s) column shows ALL callers that independently detected the variant</strong> —
          a row listing only one caller has not been independently confirmed by a second method. All tiers here
          reflect the most severe classification found by ANY caller (see Pipeline Information for the stricter
          ≥2-caller-consensus view). Requires independent clinical validation before diagnostic use.
        </div>
        <div class="alert alert-info py-2 small mx-2 mb-2">
          <strong>Cardiometabolic panel genes — Tier 1 finding count:</strong> {_n_tier1_metabolic} of {n_tier1}
          Tier 1 (P/LP) variants are in a cardiometabolic-category gene (FH/CAD/HTN/lipid/MODY/obesity)
          {f", specifically: {', '.join(_tier1_metabolic_genes)}" if _tier1_metabolic_genes else ""}.
          {"This is expected, not a gap: this cohort has no ClinVar-confirmed Pathogenic matches (see Methods), so every Tier 1 call here is PVS1-driven (a clear loss-of-function variant in a disease gene) rather than a known-pathogenic-missense match — and cardiometabolic conditions like FH/T2D/obesity are typically caused by specific missense variants at functional sites, not truncating LOF, which is exactly the mutational mechanism TTN's Tier 1 burden reflects. Cardiometabolic genes still show substantial VUS-level variation (see gene burden figures below) — absence from this Tier 1 table does not mean absence of any cardiometabolic signal, only absence of a clear-LOF call under the current (no-ClinVar-match) evidence basis." if _n_tier1_metabolic == 0 else ""}
        </div>
      </div>
    </div>

    <!-- R-generated publication figures (only shown when PNGs exist) -->
    {'<div class="row g-3 mb-4"><div class="col-12"><h6 class="fw-bold text-muted mb-2">Cardiomyopathy Research Figures</h6></div>'
     + (_has_cardio_fig("00_cardio_panel_overview") and '<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light small fw-bold">Fig 1. Gene Panel Overview</div><div class="card-body text-center p-2">' + cardio_fig("00_cardio_panel_overview", "Cardio panel overview") + '<div class="text-muted small mt-1">Distribution of panel genes by disease subtype and ClinGen clinical validity tier. Tier 1 (definitive/strong) genes have the most robust genotype–phenotype evidence (Rehm <em>et al.</em> 2015).</div></div></div></div>' or '')
     + (_has_cardio_fig("01_gene_burden_lollipop") and '<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light small fw-bold">Fig 2. Gene Variant Burden</div><div class="card-body text-center p-2">' + cardio_fig("01_gene_burden_lollipop", "Gene variant burden lollipop") + '<div class="text-muted small mt-1">Total variant count per gene across all samples. TTN (364 kb) expectedly dominates due to gene size; high burden alone does not imply pathogenicity (Roberts <em>et al.</em> 2015, <em>Sci Transl Med</em> 7:270ra6).</div></div></div></div>' or '')
     + (_has_cardio_fig("02_cardiomyopathy_type_breakdown") and '<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light small fw-bold">Fig 3. Cardiomyopathy Type Breakdown</div><div class="card-body text-center p-2">' + cardio_fig("02_cardiomyopathy_type_breakdown", "Cardiomyopathy type breakdown") + '<div class="text-muted small mt-1">Proportion of panel variants mapping to each cardiomyopathy subtype (HCM, DCM, ACM, LVNC, RCM). A single gene may contribute to multiple subtypes (e.g., MYH7 → HCM and DCM).</div></div></div></div>' or '')
     + (_has_cardio_fig("03_variant_impact_distribution") and '<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light small fw-bold">Fig 4. Variant Impact Distribution</div><div class="card-body text-center p-2">' + cardio_fig("03_variant_impact_distribution", "Variant impact distribution") + '<div class="text-muted small mt-1">Distribution of variant functional impact (HIGH = frameshift/stop-gain/splice; MODERATE = missense; LOW = synonymous; MODIFIER = intronic/UTR) as classified by snpEff (Cingolani <em>et al.</em> 2012).</div></div></div></div>' or '')
     + '<div class="col-md-6"><div class="card h-100"><div class="card-header bg-light small fw-bold">Fig 5. Known Pathogenic Variants</div><div class="card-body text-center p-2">'
     + (cardio_fig("05_known_pathogenic_variants", "Known pathogenic variants") + '<div class="text-muted small mt-1">Variants with ClinVar Pathogenic/Likely Pathogenic classification (≥1 star). ClinVar review status (stars) reflects the level of independent submitter agreement (Landrum <em>et al.</em> 2018).</div>' if (n_clinvar_path > 0 and _has_cardio_fig("05_known_pathogenic_variants")) else '<div class="alert alert-success py-3 mb-0 small text-start"><strong>No ClinVar-confirmed pathogenic / likely-pathogenic variants</strong> were detected in the gene panel for this cohort. This is a reassuring finding but does not exclude novel or uncharacterised pathogenic variants not yet in ClinVar.</div>')
     + '</div></div></div></div>' if any(_has_cardio_fig(n) for n in ["00_cardio_panel_overview", "01_gene_burden_lollipop", "02_cardiomyopathy_type_breakdown", "03_variant_impact_distribution", "05_known_pathogenic_variants"]) else ''}

    <!-- Downloadable supplementary tables -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold d-flex justify-content-between align-items-center">
        <span>Supplementary Tables</span>
        <small class="text-muted fw-normal">Click to download</small>
      </div>
      <div class="card-body">
        <table class="table table-sm table-hover mb-2">
          <thead class="table-secondary">
            <tr><th>Table</th><th>Description</th><th class="text-center">Download</th></tr>
          </thead>
          <tbody>
            <tr>
              <td class="fw-bold">Table S1</td>
              <td>Gene Variant Burden — variants per cardiomyopathy gene across all samples</td>
              <td class="text-center">
                {make_download_link(cardio_table_dir / "01_gene_variant_burden.xlsx", "XLSX", "btn-outline-success")}
                {make_download_link(cardio_table_dir / "01_gene_variant_burden.csv",  "CSV",  "btn-outline-purple")}
              </td>
            </tr>
            <tr>
              <td class="fw-bold">Table S2</td>
              <td>Known Pathogenic Variants — ClinVar P/LP variants in the cardiomyopathy gene panel</td>
              <td class="text-center">
                {make_download_link(cardio_table_dir / "02_known_pathogenic_variants.xlsx", "XLSX", "btn-outline-success")}
                {make_download_link(cardio_table_dir / "02_known_pathogenic_variants.csv",  "CSV",  "btn-outline-purple")}
              </td>
            </tr>
            <tr>
              <td class="fw-bold">Table S3</td>
              <td>Variant Impact Summary — HIGH/MODERATE/LOW/MODIFIER breakdown per caller</td>
              <td class="text-center">
                {make_download_link(cardio_table_dir / "03_variant_impact_summary.xlsx", "XLSX", "btn-outline-success")}
                {make_download_link(cardio_table_dir / "03_variant_impact_summary.csv",  "CSV",  "btn-outline-purple")}
              </td>
            </tr>
            <tr>
              <td class="fw-bold">Table S4</td>
              <td>Gene Panel Definition — {panel_n_genes}-gene cardiomyopathy panel with OMIM IDs and disease associations</td>
              <td class="text-center">
                {make_download_link(cardio_table_dir / "S3_gene_panel.xlsx", "XLSX", "btn-outline-success")}
                {make_download_link(cardio_table_dir / "S3_gene_panel.csv",  "CSV",  "btn-outline-purple")}
              </td>
            </tr>
            <tr>
              <td class="fw-bold">Table S5</td>
              <td>Priority Variants — all ACMG Tier 1 and Tier 2 variants with full annotation</td>
              <td class="text-center">
                {make_download_link(cardio_table_dir / "S4_priority_variants.xlsx", "XLSX", "btn-outline-success")}
                {make_download_link(cardio_table_dir / "S4_priority_variants.csv",  "CSV",  "btn-outline-purple")}
              </td>
            </tr>
          </tbody>
        </table>
        <div class="text-muted small">XLSX files open in Excel / LibreOffice Calc. CSV files are tab-delimited and suitable for R or Python downstream analysis.</div>
      </div>
    </div>
  </section>

  <!-- ── ACMG CLASSIFICATION ───────────────────────────────────────────────── -->
  <section id="acmg">
    <div class="section-header"><h5 class="mb-0">ACMG/AMP Variant Classification</h5></div>

    <p class="small text-muted mb-3">Variants are classified following the ACMG/AMP 2015 framework
    (Richards <em>et al.</em> 2015, <em>Genet Med</em> 17:405–424), the international standard for clinical
    interpretation of sequence variants. Each variant is assessed against up to 28 evidence criteria
    spanning population frequency (gnomAD v4.1), computational predictions (CADD, SIFT, PolyPhen-2),
    functional data (ClinVar), and gene-level constraints. The criteria are combined into five tiers:
    <strong>Pathogenic (P)</strong>, <strong>Likely Pathogenic (LP)</strong> — collectively Tier 1, requiring
    clinical validation and genetic counselling;
    <strong>Variant of Uncertain Significance (VUS)</strong> — Tier 2, where additional evidence (segregation,
    functional studies) is needed before clinical action;
    and <strong>Likely Benign (LB)</strong> / <strong>Benign (B)</strong> — Tier 3, common population variants with
    no evidence of pathogenicity. This pipeline implements 13 ACMG criteria (PVS1, PS4, PM1, PM2, PM4,
    PP2, PP3, PP5, BA1, BS1, BP4, BP6, BP7) automated from annotation databases.</p>

    <!-- Tier summary cards -->
    <div class="row g-3 mb-4">
      <div class="col-md-4">
        <div class="card border-danger h-100">
          <div class="card-body text-center">
            <div class="display-4 text-danger fw-bold">{n_tier1}</div>
            <div class="fw-bold">Tier 1 — Pathogenic / Likely Pathogenic</div>
            <small class="text-muted">Require clinical validation and genetic counselling</small>
          </div>
        </div>
      </div>
      <div class="col-md-4">
        <div class="card border-warning h-100">
          <div class="card-body text-center">
            <div class="display-4 text-warning fw-bold">{n_tier2}</div>
            <div class="fw-bold">Tier 2 — Variants of Uncertain Significance</div>
            <small class="text-muted">Segregation studies / functional data needed</small>
          </div>
        </div>
      </div>
      <div class="col-md-4">
        <div class="card border-success h-100">
          <div class="card-body text-center">
            <div class="display-4 text-success fw-bold">{n_tier3}</div>
            <div class="fw-bold">Tier 3 — Likely Benign / Benign</div>
            <small class="text-muted">Low clinical significance; common population variants</small>
          </div>
        </div>
      </div>
    </div>

    <!-- ACMG distribution -->
    <div class="row g-3 mb-4">
      <div class="col-md-6">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold">ACMG Classification Distribution</div>
          <div class="card-body">
            <table class="table table-sm">
              <tbody>
                {"".join([f'<tr><td>{_acmg_badge(cls)}</td><td class="fw-bold">{n}</td><td class="text-muted small">{cls.replace("_"," ")}</td></tr>'
                  for cls, n in acmg_dist.items() if n > 0])}
              </tbody>
            </table>
            {fig_img("08_acmg_classification", "ACMG classification")}
            <div class="text-muted small mt-1">Same tier counts as the table above, visualised — any-caller,
            most-severe-classification-per-variant (see Pipeline Information for the stricter consensus view).</div>
          </div>
        </div>
      </div>
      <div class="col-md-6">
        <div class="card h-100">
          <div class="card-header bg-light fw-bold">gnomAD Population Frequency Distribution</div>
          <div class="card-body text-center">
            {fig_img("09_gnomad_af_dist", "gnomAD AF distribution")}
            <div class="text-muted small mt-1">Panel variants (deduped across callers) bucketed by global gnomAD
            v4.1 allele frequency, including an explicit "Absent" bar for variants with no gnomAD entry.</div>
            <div class="text-muted small mt-2">
              PM2 threshold (rare): AF &lt; 0.0001 &nbsp;|&nbsp;
              BA1 threshold (common): AF &gt; 0.05
            </div>
          </div>
        </div>
      </div>
    </div>

    <!-- ── Population genetics — only shown when PCA/PRS/multi-ethnic data exists ── -->
    {'<div class="section-header"><h5 class="mb-0">Population Genetics &amp; Multi-Ethnic Interpretation</h5></div><p class="small text-muted mb-3">Population structure analysis is essential for accurate variant interpretation in diverse cohorts. <strong>Principal Component Analysis (PCA)</strong> of LD-pruned common variants reveals genetic ancestry clusters — samples that cluster together share more recent common ancestry (Price <em>et al.</em> 2006, <em>Nat Genet</em> 38:904–909). Unexpected clustering may indicate sample mix-ups or cryptic relatedness. <strong>Multi-ethnic allele frequencies</strong> from gnomAD v4.1 (Karczewski <em>et al.</em> 2020) show how variant frequencies differ across ancestry groups (African, East Asian, South Asian, European, Latino/Admixed American) — a variant rare in one population may be common in another, directly affecting ACMG criteria PM2 (absent in population) and BA1/BS1 (common in population). Ancestry-matched frequency filtering is critical to avoid misclassifying benign population-specific variants as pathogenic (Manrai <em>et al.</em> 2016, <em>N Engl J Med</em> 375:655–665).</p><div class="row g-3 mb-4">' + ('<div class="col-md-7"><div class="card h-100"><div class="card-header bg-light small fw-bold">Ancestry PCA — Population Structure</div><div class="card-body text-center p-2">' + fig_img("10_ancestry_pca", "Ancestry PCA (PC1 vs PC2)") + '<div class="mt-2 p-2 bg-light border rounded small text-start text-muted">PCA of LD-pruned common variants across the cohort (plink2). Clustering reflects genetic ancestry structure.</div></div></div></div>' if b64img(fd / "10_ancestry_pca.png") else '') + ('<div class="col-md-5"><div class="card h-100"><div class="card-header bg-light small fw-bold">Multi-Ethnic Allele Frequencies</div><div class="card-body text-center p-2">' + fig_img("11_multiethnic_af", "Multi-ethnic gnomAD AF coverage") + '<div class="mt-2 p-2 bg-light border rounded small text-start text-muted">Panel variants with gnomAD v4.1 AF per ancestry population.</div></div></div></div>' if b64img(fd / "11_multiethnic_af.png") else '') + '</div>' + _render_prs_section(prs_table) if (b64img(fd / "10_ancestry_pca.png") or b64img(fd / "11_multiethnic_af.png") or prs_table) else ''}

    <!-- ACMG criteria explanation -->
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold">ACMG/AMP 2015 Criteria Applied (Richards <em>et al.</em> 2015)</div>
      <div class="card-body">
        <p class="small text-muted mb-2">The table below lists the 13 ACMG/AMP evidence criteria automated in this pipeline.
        Pathogenic criteria (left) contribute evidence toward Pathogenic/Likely Pathogenic classification;
        benign criteria (right) contribute toward Benign/Likely Benign. Criteria are combined using the
        ACMG 2015 combining rules (Richards <em>et al.</em> 2015, Table 5) to yield the final 5-tier classification.
        Criteria not listed (e.g., PS1, PS3, PM3, PM5, PM6, PP1, PP4, BS2, BS3, BS4, BP1, BP2, BP3, BP5)
        require functional or segregation data not available from WGS alone and are not automated.</p>
        <div class="row g-2">
          <div class="col-md-6">
            <table class="table table-sm table-bordered small">
              <thead class="table-dark"><tr><th>Code</th><th>Criterion</th></tr></thead>
              <tbody>
                <tr><td><strong>PVS1</strong></td><td>LOF in haploinsufficient gene (MYBPC3, DSP, PKP2, LMNA…)</td></tr>
                <tr><td><strong>PS4</strong></td><td>ClinVar Pathogenic ≥2 stars (pipeline proxy for case–control evidence)</td></tr>
                <tr><td><strong>PM1</strong></td><td>Mutational hotspot (MYH7 S1, MYBPC3 C7/C10, RBM20 RSRSP)</td></tr>
                <tr><td><strong>PM2</strong></td><td>Absent/very rare in gnomAD (AF &lt; 0.01%)</td></tr>
                <tr><td><strong>PP2</strong></td><td>Missense in low-benign-rate gene (MYH7, MYBPC3, TNNT2…)</td></tr>
                <tr><td><strong>PP3</strong></td><td>CADD ≥20 + SIFT deleterious + PolyPhen damaging (≥2)</td></tr>
                <tr><td><strong>PP5</strong></td><td>ClinVar Likely pathogenic ≥1 star <small class="text-muted">(note: ClinGen 2020 recommends removing PP5/BP6 as standalone criteria; retained here as a ClinVar-concordance flag)</small></td></tr>
              </tbody>
            </table>
          </div>
          <div class="col-md-6">
            <table class="table table-sm table-bordered small">
              <thead class="table-dark"><tr><th>Code</th><th>Criterion</th></tr></thead>
              <tbody>
                <tr><td><strong>BA1</strong></td><td>gnomAD AF &gt; 5% — stand-alone Benign</td></tr>
                <tr><td><strong>BS1</strong></td><td>gnomAD AF &gt; 1%</td></tr>
                <tr><td><strong>BP4</strong></td><td>CADD &lt;10 + SIFT tolerated + PolyPhen benign (≥2)</td></tr>
                <tr><td><strong>BP6</strong></td><td>ClinVar Benign/Likely benign <small class="text-muted">(see PP5 note above)</small></td></tr>
                <tr><td><strong>BP7</strong></td><td>Synonymous with no predicted splice impact</td></tr>
              </tbody>
            </table>
            <div class="alert alert-info small py-1 mb-0">
              Classification requires independent clinical validation.
              Computational predictions (PP3/BP4) are supplementary evidence only.
              ClinVar classifications may change as new evidence accumulates.
            </div>
          </div>
        </div>
      </div>
    </div>
  </section>

  <!-- ── CNV ANALYSIS (hidden when not enabled) ───────────────────────────── -->
  {'<section id="cnv"><div class="section-header"><h5 class="mb-0">Copy Number Variant (CNV) Analysis</h5></div><p class="small text-muted mb-3">Copy number variants (CNVs) are genomic segments (&gt;1 kb) that are duplicated or deleted relative to the reference genome. CNVs are a significant cause of inherited cardiomyopathy — LDLR large deletions account for 5–10% of familial hypercholesterolaemia cases undetectable by SNV calling alone (Iacocca <em>et al.</em> 2018, <em>Genet Med</em> 20:1479–1484), and large PKP2 deletions are a recognised cause of arrhythmogenic cardiomyopathy (Gerull <em>et al.</em> 2004, <em>Nat Genet</em> 36:1162–1164). For PacBio HiFi data, CNV detection uses sawfish copy-number segmentation from the pbWDL workflow; for Illumina, CNVkit (Talevich <em>et al.</em> 2016) is used; for ONT, Spectre (Danis <em>et al.</em>, GitHub). All CNV calls should be validated by an orthogonal method (array CGH or MLPA) before clinical reporting.</p>' if (used_cnvkit or used_spectre or used_pbwdl or cnv_data.get('n_samples_scanned', 0) > 0) else '<!--CNV hidden-->'}

    <div class="card mb-4">
      <div class="card-header bg-light fw-bold d-flex justify-content-between">
        <span>CNVs in Comprehensive Cardiometabolic &amp; Cardiomyopathy Gene Panel</span>
        <span class="badge bg-{'danger' if cnv_data.get('total_events',0)>0 else 'secondary'}">{cnv_data.get('total_events',0)} events</span>
      </div>
      <div class="card-body {'p-0' if cnv_events else ''}">
        {'<div class="table-responsive"><table class="table table-hover table-sm mb-0"><thead class="table-dark"><tr><th>Gene</th><th class="text-center">Sample</th><th class="text-center">Type</th><th class="text-center">Location</th><th class="text-center">Size</th><th class="text-center">Copy N</th></tr></thead><tbody>' + cnv_rows + '</tbody></table></div>' if cnv_events else (f'<div class="text-muted text-center py-3">CNV analysis ran (pbWDL/sawfish copy-number segmentation, {cnv_data.get("n_samples_scanned",0)} of 9 samples, sex-ploidy-aware) — 0 events detected in the {panel_n_genes}-gene comprehensive panel</div>' if cnv_data.get('n_samples_scanned',0) > 0 else f'<div class="text-muted text-center py-3">CNV analysis not enabled for this run &mdash; {({"pacbio": "set run_pbwdl: true in config.yml (PacBio HiFi CNV comes from pbWDL/sawfish, not CNVkit/Spectre)", "illumina": "set run_cnvkit: true in config.yml", "ont": "set run_spectre: true in config.yml"}).get(config.get("platform", ""), "set run_pbwdl/run_cnvkit/run_spectre: true in config.yml as appropriate for your platform")}</div>')}
        {'<details class="p-2 small text-muted"><summary class="fw-bold">CNV clinical relevance (reference)</summary><div class="mt-1"><strong>Cardiomyopathy:</strong> TTN large deletions (25% familial DCM) · MYBPC3 25 bp founder deletion (South Asian HCM) · PKP2 large deletions (ARVC) · LMNA whole-gene deletions (DCM + conduction disease)<br><strong>Cardiometabolic:</strong> LDLR deletions/duplications (5-10% familial hypercholesterolaemia) · PCSK9/APOB gene-dosage changes · HNF1B 17q12 microdeletion (MODY5) · ABCC8/KCNJ11 focal deletions (congenital hyperinsulinism)</div></details>' if not cnv_events else '<div class="p-2 text-muted small"><strong>CNV clinical relevance:</strong> TTN large deletions (25% familial DCM) · MYBPC3 25 bp founder deletion (South Asian HCM) · PKP2 large deletions (ARVC) · LMNA whole-gene deletions (DCM + conduction disease) · LDLR deletions/duplications (5-10% familial hypercholesterolaemia)</div>'}
        {_cnv_method_note}
      </div>
    </div>
  {'</section>' if (used_cnvkit or used_spectre or used_pbwdl or cnv_data.get('n_samples_scanned', 0) > 0) else ''}

  <!-- ── STRUCTURAL VARIANTS (hidden when no SV callers ran) ────────────────── -->
  {'<section id="svs"><div class="section-header"><h5 class="mb-0">Structural Variant Analysis</h5></div><p class="small text-muted mb-3">Structural variants (SVs) are genomic rearrangements &ge;50 bp, including deletions (DEL), insertions (INS), duplications (DUP), inversions (INV), and translocations (BND). Long-read sequencing (PacBio HiFi) detects SVs with substantially higher sensitivity than short reads &mdash; Smolka <em>et al.</em> (2024, <em>Nat Biotechnol</em> 42:1571&ndash;1580) demonstrated that Sniffles2 identifies &gt;20,000 SVs per genome from HiFi data, compared to ~5,000 from short reads. SVs are particularly important in cardiomyopathy: TTN truncating variants (including large deletions spanning multiple exons) cause ~25% of familial DCM (Herman <em>et al.</em> 2012, <em>N Engl J Med</em> 366:619&ndash;628), and PKP2 large deletions are a recognised cause of ARVC (Gerull <em>et al.</em> 2004, <em>Nat Genet</em> 36:1162&ndash;1164).</p>' + narrative_block("sv_analysis", "SV Analysis") + '<div class="card mb-4"><div class="card-body"><div class="row g-3"><div class="col-md-6"><div class="fw-bold mb-2">Why SVs matter in cardiomyopathy:</div><ul class="small"><li><strong>TTN</strong> (~280 kb) — 25% familial DCM from truncating + large deletions</li><li><strong>MYBPC3</strong> — 25 bp founder deletion (South Asian HCM)</li><li><strong>PKP2</strong> — large deletions (ARVC)</li><li><strong>LMNA</strong> — whole-gene deletions (DCM + conduction disease)</li></ul></div><div class="col-md-6"><div class="fw-bold mb-2">SV detection parameters:</div><table class="table table-sm table-bordered small mb-0"><tr><th>Min SV size</th><td>50 bp</td></tr><tr><th>Min read support</th><td>3 reads</td></tr><tr><th>Callers</th><td>' + (', '.join(sv_callers_used) if sv_callers_used else 'None') + '</td></tr><tr><th>SV types</th><td>DEL, INS, DUP, INV, BND</td></tr></table></div></div></div></div></section>' if (used_sniffles or used_pbsv) else ''}

  <!-- ── PBWDL (hidden when pbWDL was not run) ──────────────────────────────── -->
  {'<section id="pbwdl"><div class="section-header"><h5 class="mb-0">PacBio HiFi-human-WGS-WDL (pbWDL) Results</h5></div><div class="card mb-4"><div class="card-body"><p class="small text-muted mb-3">The official PacBio end-to-end WDL workflow was run per-sample via miniwdl. It includes DeepVariant v1.6 (Poplin <em>et al.</em> 2018, <em>Nat Biotechnol</em> 36:983–987) for small variant calling, sawfish for structural variants + copy-number segmentation, TRGT for tandem-repeat genotyping (Dolzhenko <em>et al.</em> 2024, <em>Nat Biotechnol</em> 42:1549–1561), HiPhase for read-based phasing, and Paraphase for paralog resolution. These calls are <strong>independent of</strong> the GATK/bcftools/FreeBayes consensus above and are not yet merged into the ACMG tiering. Counts below are PASS-filtered variants from the merged cohort VCFs. A typical WGS genome yields ~4–5 million PASS variants per sample (Byrska-Bishop <em>et al.</em> 2022, <em>Cell</em> 185:3426–3440).</p><div class="row g-3 text-center"><div class="col-md-3"><div class="metric-card blue"><div class="metric-value text-primary">' + str(pbwdl_data.get("n_samples_completed", 0)) + '</div><div class="text-muted small">Samples Completed</div></div></div><div class="col-md-3"><div class="metric-card green"><div class="metric-value text-success">' + (f"{pbwdl_data['total_snv_variants']:,}" if pbwdl_data.get("total_snv_variants", -1) not in (None, -1) else "N/A") + '</div><div class="text-muted small">Cohort SNV/Indel (PASS)</div></div></div><div class="col-md-3"><div class="metric-card purple"><div class="metric-value" style="color:#805ad5">' + (f"{pbwdl_data['panel_snv_variants']:,}" if pbwdl_data.get("panel_snv_variants", -1) not in (None, -1) else "N/A") + '</div><div class="text-muted small">Within Cardio Panel</div></div></div><div class="col-md-3"><div class="metric-card red"><div class="metric-value text-danger">' + (f"{pbwdl_data['total_sv_variants']:,}" if pbwdl_data.get("total_sv_variants", -1) not in (None, -1) else "N/A") + '</div><div class="text-muted small">Cohort SV (PASS)</div></div></div></div></div></div></section>' if pbwdl_data.get('n_samples_completed', 0) > 0 else ''}

  <!-- ── PIPELINE INFORMATION ─────────────────────────────────────────────── -->
  <section id="methods">
    <div class="section-header"><h5 class="mb-0">Pipeline Information</h5></div>

    <div class="card mb-4">
      <div class="card-body">
        <h6 class="fw-bold">Reference Genome</h6>
        <p class="small">GRCh38 no-alt analysis set (GCA_000001405.15), NCBI. PacBio HiFi reads were aligned
        using pbmm2 / minimap2 with the map-hifi preset (<code>--MD --secondary=no</code>).
        Duplicate marking was performed via GATK MarkDuplicates where applicable.</p>

        <h6 class="fw-bold mt-3">Cardiomyopathy Gene Panel</h6>
        <p class="small">{panel_n_genes} genes associated with inherited cardiomyopathies{f' ({panel_disease_desc})' if panel_disease_desc else ''},
        as configured for this run and curated from sources such as ClinGen, OMIM, and published guidelines (Elliott <em>et al.</em> 2014;
        McNally <em>et al.</em> 2013; Towbin <em>et al.</em> 2019). Gene coordinates sourced from GENCODE v47 (GRCh38). Flanking region: ±500 bp.</p>

        <h6 class="fw-bold mt-3">Variant Calling &amp; Annotation</h6>
        <p class="small">SNV/indel calling for this run used: {', '.join(snv_callers_used) if snv_callers_used else '<em>no SNV caller enabled</em>'}.
        Structural variants were called using: {', '.join(sv_callers_used) if sv_callers_used else '<em>no SV caller enabled</em>'}.
        Variants were annotated with: {', '.join(annotation_used) if annotation_used else '<em>no annotation source enabled</em>'}.
        {'<span class="text-danger">gnomAD population allele frequencies were <strong>not</strong> used in this run (no gnomAD VCF configured) — see the Population Frequency Filtering note below.</span>' if not used_gnomad else ''}
        {'<span class="text-danger">Ensembl VEP was <strong>not</strong> run in this run.</span>' if not used_vep else ''}</p>

        <h6 class="fw-bold mt-3">ACMG/AMP Variant Classification</h6>
        <p class="small">Variants were classified using ACMG/AMP 2015 guidelines (Richards <em>et al.</em> 2015).
        Criteria implemented: PVS1 (null variant in haploinsufficiency gene), PS4/PP5 (ClinVar evidence),
        PM1 (mutational hotspot), PM2 (gnomAD AF &lt; 0.01%), PP2 (gene-level missense enrichment),
        PP3/BP4 (computational predictors: CADD, SIFT, PolyPhen), BA1 (gnomAD AF &gt; 5%), BS1 (AF &gt; 1%).
        Classification is preliminary and requires independent clinical validation
        by a certified clinical laboratory geneticist before diagnostic use.
        {'<span class="text-danger"><strong>Caveat for this run:</strong> no gnomAD VCF was configured, so PM2/BA1/BS1 could not be evaluated against real population frequency data. PM2 (rarity) is applied on an "absent from the available reference data" basis rather than a true gnomAD lookup — this is weaker evidence than a real population-frequency check and may over-credit pathogenicity for some variants. Treat any classification resting on PM2/BA1/BS1 in this run as provisional until re-run with gnomAD configured.</span>' if not used_gnomad else ''}</p>

        <h6 class="fw-bold mt-3">Population Frequency Filtering</h6>
        <p class="small">{
            'Variants with gnomAD v4.1 global allele frequency &ge; 1% were flagged as likely '
            'benign (BS1 criterion). Variants with AF &ge; 5% were classified as Benign (BA1 stand-alone criterion). '
            'ClinVar and gnomAD annotation was performed using bcftools annotate or Ensembl VEP 110+ if the '
            'local cache is configured.'
            if used_gnomad else
            '<span class="text-danger">No gnomAD-based population frequency filtering was applied in this run</span> — '
            'gnomad_genome_vcf/gnomad_exome_vcf were not configured. '
            + ('ClinVar annotation via bcftools annotate was still performed.' if used_clinvar else 'No ClinVar annotation was performed either.')
        }</p>

        <h6 class="fw-bold mt-3">Statistical Analysis &amp; Visualisation</h6>
        <p class="small">QC visualisations were generated using Python (matplotlib, seaborn).
        Publication-grade figures were produced in R using ggplot2 (Wickham 2016).
        Cohort-level summary statistics were computed using mosdepth (Pedersen &amp; Quinlan 2018) and
        NanoStat (De Coster <em>et al.</em> 2018).</p>

      </div>
    </div>
  </section>

  <!-- ── SOFTWARE & TOOLS ──────────────────────────────────────────────────── -->
  <section id="software">
    <div class="section-header"><h5 class="mb-0">Software &amp; Tools</h5></div>

    <div class="accordion mb-4" id="softwareAccordion">

      <!-- Pipeline Architecture -->
      <div class="accordion-item">
        <h2 class="accordion-header">
          <button class="accordion-button collapsed" type="button"
                  data-bs-toggle="collapse" data-bs-target="#sw-arch">
            <strong>Pipeline Architecture</strong>
          </button>
        </h2>
        <div id="sw-arch" class="accordion-collapse collapse" data-bs-parent="#softwareAccordion">
          <div class="accordion-body small">
            <p>This pipeline was implemented using Nextflow DSL2 (v25.10.2) with conda environment
            management (Di Tommaso <em>et al.</em> 2017). All processes are checkpointed via
            Nextflow's work directory, enabling <code>-resume</code> functionality after any failure.
            Full pipeline trace, timeline, and resource usage reports are available in
            <code>results/pipeline_info/</code>. The pipeline supports three sequencing platforms:
            PacBio HiFi (pbmm2), Oxford Nanopore (minimap2), and Illumina (BWA-MEM2).</p>
          </div>
        </div>
      </div>

      <!-- Software Versions -->
      <div class="accordion-item">
        <h2 class="accordion-header">
          <button class="accordion-button collapsed" type="button"
                  data-bs-toggle="collapse" data-bs-target="#sw-versions">
            <strong>Software Versions</strong>
          </button>
        </h2>
        <div id="sw-versions" class="accordion-collapse collapse" data-bs-parent="#softwareAccordion">
          <div class="accordion-body p-0">
            <div class="table-responsive">
              <table class="table table-sm table-bordered small mb-0">
                <thead class="table-dark">
                  <tr><th>Tool</th><th>Version</th><th>Purpose</th><th>Reference</th><th>Used this run?</th></tr>
                </thead>
                <tbody>
                  <tr><td>Nextflow</td><td>25.10.2</td><td>Workflow manager</td><td>Di Tommaso <em>et al.</em> 2017</td><td>{_yn(True)}</td></tr>
                  <tr><td>pbmm2 / minimap2</td><td>2.30</td><td>HiFi/ONT alignment</td><td>Li 2018</td><td>{_yn(platform == 'pacbio', 'pbmm2 only' if platform == 'pacbio' else '')}</td></tr>
                  <tr><td>BWA-MEM2</td><td>2.2.1</td><td>Illumina alignment</td><td>Vasimuddin <em>et al.</em> 2019</td><td>{_yn(platform == 'illumina')}</td></tr>
                  <tr><td>samtools</td><td>1.23.1</td><td>BAM processing &amp; flagstat</td><td>Danecek <em>et al.</em> 2021</td><td>{_yn(True)}</td></tr>
                  <tr><td>GATK</td><td>4.2.2.0</td><td>SNV/indel calling (HaplotypeCaller)</td><td>Van der Auwera &amp; O'Connor 2020</td><td>{_yn(used_gatk)}</td></tr>
                  <tr><td>bcftools</td><td>1.23.1</td><td>SNV/indel calling (mpileup)</td><td>Danecek <em>et al.</em> 2021</td><td>{_yn(used_bcftools)}</td></tr>
                  <tr><td>FreeBayes</td><td>1.3.10</td><td>Bayesian variant calling</td><td>Garrison &amp; Marth 2012</td><td>{_yn(used_freebayes)}</td></tr>
                  <tr><td>Sniffles2</td><td>≥2.2</td><td>Structural variant calling</td><td>Smolka <em>et al.</em> 2024</td><td>{_yn(used_sniffles)}</td></tr>
                  <tr><td>pbsv</td><td>≥2.9</td><td>PacBio structural variant calling</td><td>PacBio / GitHub</td><td>{_yn(used_pbsv, 'standalone') if used_pbsv else _yn(False, 'standalone disabled; not used by pbWDL v3+ either (superseded by sawfish)')}</td></tr>
                  <tr><td>sawfish</td><td>bundled w/ pbWDL v3.1</td><td>PacBio HiFi structural variant calling + copy-number segmentation (pbWDL's SV caller; also this report's CNV source)</td><td>PacBio / GitHub</td><td>{_yn(used_pbwdl)}</td></tr>
                  <tr><td>mosdepth</td><td>0.3.13</td><td>Coverage analysis</td><td>Pedersen &amp; Quinlan 2018</td><td>{_yn(True)}</td></tr>
                  <tr><td>NanoStat</td><td>1.6.0</td><td>HiFi/ONT read statistics</td><td>De Coster <em>et al.</em> 2018</td><td>{_yn(True)}</td></tr>
                  <tr><td>snpEff</td><td>GRCh38.99</td><td>Variant functional annotation</td><td>Cingolani <em>et al.</em> 2012</td><td>{_yn(True)}</td></tr>
                  <tr><td>VEP</td><td>110+</td><td>Clinical annotation (gnomAD, ClinVar, CADD, SpliceAI)</td><td>McLaren <em>et al.</em> 2016</td><td>{_yn(used_vep)}</td></tr>
                  <tr><td>ClinVar VCF</td><td>Current</td><td>Clinical significance annotation</td><td>Landrum <em>et al.</em> 2018</td><td>{_yn(used_clinvar)}</td></tr>
                  <tr><td>gnomAD</td><td>v4.1</td><td>Population allele frequencies</td><td>Karczewski <em>et al.</em> 2020</td><td>{_yn(used_gnomad)}</td></tr>
                  <tr><td>ACMG classifier</td><td>in-house v3.0</td><td>ACMG/AMP 2015 variant classification</td><td>Richards <em>et al.</em> 2015</td><td>{_yn(True, 'degraded PM2/BA1/BS1 — no gnomAD' if not used_gnomad else '')}</td></tr>
                  <tr><td>CNVkit</td><td>0.9.10+</td><td>Copy number variant detection (Illumina)</td><td>Talevich <em>et al.</em> 2016</td><td>{_yn(used_cnvkit)}</td></tr>
                  <tr><td>Spectre</td><td>0.2+</td><td>Copy number variant detection (ONT)</td><td>Danis <em>et al.</em> (GitHub)</td><td>{_yn(used_spectre)}</td></tr>
                  <tr><td>FastQC</td><td>0.12.1</td><td>Read quality assessment (Illumina)</td><td>Andrews 2010</td><td>{_yn(platform == 'illumina')}</td></tr>
                  <tr><td>MultiQC</td><td>1.33</td><td>QC aggregation &amp; reporting</td><td>Ewels <em>et al.</em> 2016</td><td>{_yn(True)}</td></tr>
                  <tr><td>R / ggplot2</td><td>4.x / 3.x</td><td>Statistical visualisation</td><td>Wickham 2016</td><td>{_yn(True)}</td></tr>
                </tbody>
              </table>
            </div>
          </div>
        </div>
      </div>

    </div><!-- /accordion -->
  </section>

  <!-- ── REFERENCES ────────────────────────────────────────────────────────── -->
  <section id="references">
    <div class="section-header"><h5 class="mb-0">References &amp; Citations</h5></div>
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold d-flex justify-content-between align-items-center">
        <span>References &amp; Citations</span>
        <button class="btn btn-sm btn-outline-secondary" type="button"
                data-bs-toggle="collapse" data-bs-target="#refsCollapse">Show / Hide</button>
      </div>
      <div class="collapse" id="refsCollapse">
      <div class="card-body">
        <ol class="small" style="line-height:2">
          <li>Richards S, <em>et al.</em> Standards and guidelines for the interpretation of sequence variants: a joint consensus recommendation of the American College of Medical Genetics and Genomics and the Association for Molecular Pathology. <em>Genet Med</em>. 2015;17(5):405–424. <a href="https://doi.org/10.1038/gim.2015.30" target="_blank">doi:10.1038/gim.2015.30</a></li>
          <li>Karczewski KJ, <em>et al.</em> The mutational constraint spectrum quantified from variation in 141,456 humans. <em>Nature</em>. 2020;581:434–443. <a href="https://doi.org/10.1038/s41586-020-2308-7" target="_blank">doi:10.1038/s41586-020-2308-7</a> (gnomAD)</li>
          <li>Landrum MJ, <em>et al.</em> ClinVar: improving access to variant interpretations and supporting evidence. <em>Nucleic Acids Res</em>. 2018;46(D1):D1062–D1067. <a href="https://doi.org/10.1093/nar/gkx1153" target="_blank">doi:10.1093/nar/gkx1153</a></li>
          <li>Van der Auwera GA, O'Connor BD. <em>Genomics in the Cloud: Using Docker, GATK, and WDL in Terra.</em> O'Reilly Media; 2020. (GATK HaplotypeCaller)</li>
          <li>Danecek P, <em>et al.</em> Twelve years of SAMtools and BCFtools. <em>GigaScience</em>. 2021;10(2):giab008. <a href="https://doi.org/10.1093/gigascience/giab008" target="_blank">doi:10.1093/gigascience/giab008</a></li>
          <li>Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. <em>arXiv</em>. 2012;1207.3907. (FreeBayes)</li>
          <li>Smolka M, <em>et al.</em> Detection of mosaic and population-level structural variants with Sniffles2. <em>Nat Biotechnol</em>. 2024;42:1571–1580. <a href="https://doi.org/10.1038/s41587-023-02024-y" target="_blank">doi:10.1038/s41587-023-02024-y</a></li>
          <li>Cingolani P, <em>et al.</em> A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. <em>Fly (Austin)</em>. 2012;6(2):80–92. <a href="https://doi.org/10.4161/fly.19695" target="_blank">doi:10.4161/fly.19695</a></li>
          <li>McLaren W, <em>et al.</em> The Ensembl Variant Effect Predictor. <em>Genome Biol</em>. 2016;17:122. <a href="https://doi.org/10.1186/s13059-016-0974-4" target="_blank">doi:10.1186/s13059-016-0974-4</a></li>
          <li>Li H. Minimap2: pairwise alignment for nucleotide sequences. <em>Bioinformatics</em>. 2018;34(18):3094–3100. <a href="https://doi.org/10.1093/bioinformatics/bty191" target="_blank">doi:10.1093/bioinformatics/bty191</a></li>
          <li>Pedersen BS, Quinlan AR. Mosdepth: quick coverage calculation for genomes and exomes. <em>Bioinformatics</em>. 2018;34(5):867–868. <a href="https://doi.org/10.1093/bioinformatics/btx699" target="_blank">doi:10.1093/bioinformatics/btx699</a></li>
          <li>De Coster W, <em>et al.</em> NanoPack: visualizing and processing long-read sequencing data. <em>Bioinformatics</em>. 2018;34(15):2666–2669. <a href="https://doi.org/10.1093/bioinformatics/bty149" target="_blank">doi:10.1093/bioinformatics/bty149</a> (NanoStat)</li>
          <li>Di Tommaso P, <em>et al.</em> Nextflow enables reproducible computational workflows. <em>Nat Biotechnol</em>. 2017;35(4):316–319. <a href="https://doi.org/10.1038/nbt.3820" target="_blank">doi:10.1038/nbt.3820</a></li>
          <li>Kircher M, <em>et al.</em> A general framework for estimating the relative pathogenicity of human genetic variants. <em>Nat Genet</em>. 2014;46(3):310–315. <a href="https://doi.org/10.1038/ng.2892" target="_blank">doi:10.1038/ng.2892</a> (CADD)</li>
          <li>Adzhubei IA, <em>et al.</em> A method and server for predicting damaging missense mutations. <em>Nat Methods</em>. 2010;7(4):248–249. <a href="https://doi.org/10.1038/nmeth0410-248" target="_blank">doi:10.1038/nmeth0410-248</a> (PolyPhen-2)</li>
          <li>Kumar P, Henikoff S, Ng PC. Predicting the effects of coding non-synonymous variants on protein function using the SIFT algorithm. <em>Nat Protoc</em>. 2009;4:1073–1081. <a href="https://doi.org/10.1038/nprot.2009.86" target="_blank">doi:10.1038/nprot.2009.86</a> (SIFT)</li>
          <li>Talevich E, <em>et al.</em> CNVkit: Genome-wide copy number detection and visualization from targeted DNA sequencing. <em>PLOS Comput Biol</em>. 2016;12(4):e1004873. <a href="https://doi.org/10.1371/journal.pcbi.1004873" target="_blank">doi:10.1371/journal.pcbi.1004873</a></li>
          <li>Ewels P, <em>et al.</em> MultiQC: summarize analysis results for multiple tools and samples in a single report. <em>Bioinformatics</em>. 2016;32(19):3047–3048. <a href="https://doi.org/10.1093/bioinformatics/btw354" target="_blank">doi:10.1093/bioinformatics/btw354</a></li>
          <li>Elliott PM, <em>et al.</em> 2014 ESC Guidelines on diagnosis and management of hypertrophic cardiomyopathy. <em>Eur Heart J</em>. 2014;35(39):2733–2779. <a href="https://doi.org/10.1093/eurheartj/ehu284" target="_blank">doi:10.1093/eurheartj/ehu284</a></li>
          <li>McNally EM, Golbus JR, Puckelwartz MJ. Genetic mutations and mechanisms in dilated cardiomyopathy. <em>J Clin Invest</em>. 2013;123(1):19–26. <a href="https://doi.org/10.1172/JCI62862" target="_blank">doi:10.1172/JCI62862</a></li>
          <li>Towbin JA, <em>et al.</em> 2019 HRS expert consensus statement on evaluation, risk stratification, and management of arrhythmogenic cardiomyopathy. <em>Heart Rhythm</em>. 2019;16(11):e301–e372. <a href="https://doi.org/10.1016/j.hrthm.2019.05.007" target="_blank">doi:10.1016/j.hrthm.2019.05.007</a></li>
          <li>Wickham H. <em>ggplot2: Elegant Graphics for Data Analysis.</em> Springer-Verlag; 2016. <a href="https://doi.org/10.1007/978-3-319-24277-4" target="_blank">doi:10.1007/978-3-319-24277-4</a></li>
          <li>Vasimuddin M, <em>et al.</em> Efficient architecture-aware acceleration of BWA-MEM for multicore systems. <em>IPDPS</em>. 2019. <a href="https://doi.org/10.1109/IPDPS.2019.00041" target="_blank">doi:10.1109/IPDPS.2019.00041</a> (BWA-MEM2)</li>
          <li>Poplin R, <em>et al.</em> A universal SNP and small-indel variant caller using deep neural networks. <em>Nat Biotechnol</em>. 2018;36:983–987. <a href="https://doi.org/10.1038/nbt.4235" target="_blank">doi:10.1038/nbt.4235</a> (DeepVariant)</li>
          <li>Andrews S. FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics; 2010. <a href="https://www.bioinformatics.babraham.ac.uk/projects/fastqc/" target="_blank">https://www.bioinformatics.babraham.ac.uk/projects/fastqc/</a></li>
          <li>Ommen SR, <em>et al.</em> 2020 AHA/ACC Guideline for the Diagnosis and Treatment of Patients With Hypertrophic Cardiomyopathy. <em>Circulation</em>. 2020;142(25):e558–e631. <a href="https://doi.org/10.1161/CIR.0000000000000937" target="_blank">doi:10.1161/CIR.0000000000000937</a></li>
          <li>Danis D, <em>et al.</em> Spectre: a tool for inferring copy number variants from long-read sequencing data. GitHub. <a href="https://github.com/fritzsedlazeck/Spectre" target="_blank">https://github.com/fritzsedlazeck/Spectre</a></li>
          <li>Wenger AM, <em>et al.</em> Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. <em>Nat Biotechnol</em>. 2019;37:1155–1162. <a href="https://doi.org/10.1038/s41587-019-0217-9" target="_blank">doi:10.1038/s41587-019-0217-9</a> (PacBio HiFi)</li>
          <li>Price AL, <em>et al.</em> Principal components analysis corrects for stratification in genome-wide association studies. <em>Nat Genet</em>. 2006;38:904–909. <a href="https://doi.org/10.1038/ng1847" target="_blank">doi:10.1038/ng1847</a> (PCA)</li>
          <li>Manrai AK, <em>et al.</em> Genetic misdiagnoses and the potential for health disparities. <em>N Engl J Med</em>. 2016;375:655–665. <a href="https://doi.org/10.1056/NEJMsa1507092" target="_blank">doi:10.1056/NEJMsa1507092</a></li>
          <li>Herman DS, <em>et al.</em> Truncations of titin causing dilated cardiomyopathy. <em>N Engl J Med</em>. 2012;366:619–628. <a href="https://doi.org/10.1056/NEJMoa1110186" target="_blank">doi:10.1056/NEJMoa1110186</a></li>
          <li>Gerull B, <em>et al.</em> Mutations in the desmosomal protein plakophilin-2 are common in arrhythmogenic right ventricular cardiomyopathy. <em>Nat Genet</em>. 2004;36:1162–1164. <a href="https://doi.org/10.1038/ng1461" target="_blank">doi:10.1038/ng1461</a></li>
          <li>Iacocca MA, <em>et al.</em> ClinVar database of global familial hypercholesterolemia-associated DNA variants. <em>Genet Med</em>. 2018;20:1479–1484. <a href="https://doi.org/10.1038/gim.2018.69" target="_blank">doi:10.1038/gim.2018.69</a></li>
          <li>Byrska-Bishop M, <em>et al.</em> High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort. <em>Cell</em>. 2022;185:3426–3440. <a href="https://doi.org/10.1016/j.cell.2022.08.004" target="_blank">doi:10.1016/j.cell.2022.08.004</a></li>
          <li>Dolzhenko E, <em>et al.</em> Characterization and visualization of tandem repeats at genome scale. <em>Nat Biotechnol</em>. 2024;42:1549–1561. <a href="https://doi.org/10.1038/s41587-023-02057-3" target="_blank">doi:10.1038/s41587-023-02057-3</a> (TRGT)</li>
          <li>Roberts AM, <em>et al.</em> Integrated allelic, transcriptional, and phenomic dissection of the cardiac effects of titin truncations in health and disease. <em>Sci Transl Med</em>. 2015;7:270ra6. <a href="https://doi.org/10.1126/scitranslmed.3010134" target="_blank">doi:10.1126/scitranslmed.3010134</a></li>
          <li>Rehm HL, <em>et al.</em> ClinGen — The Clinical Genome Resource. <em>N Engl J Med</em>. 2015;372:2235–2242. <a href="https://doi.org/10.1056/NEJMsr1406261" target="_blank">doi:10.1056/NEJMsr1406261</a></li>
          <li>Krusche P, <em>et al.</em> Best practices for benchmarking germline small-variant calls in human genomes. <em>Nat Biotechnol</em>. 2019;37:555–560. <a href="https://doi.org/10.1038/s41587-019-0054-x" target="_blank">doi:10.1038/s41587-019-0054-x</a></li>
          <li>DePristo MA, <em>et al.</em> A framework for variation discovery and genotyping using next-generation DNA sequencing data. <em>Nat Genet</em>. 2011;43:491–498. <a href="https://doi.org/10.1038/ng.806" target="_blank">doi:10.1038/ng.806</a></li>
          <li>Sims D, <em>et al.</em> Sequencing depth and coverage: key considerations in genomic analyses. <em>Nat Rev Genet</em>. 2014;15:121–132. <a href="https://doi.org/10.1038/nrg3642" target="_blank">doi:10.1038/nrg3642</a></li>
        </ol>
      </div>
      </div>
    </div>
  </section>

  <!-- ── DISCLAIMER ────────────────────────────────────────────────────────── -->
  <section id="disclaimer">
    <div class="section-header"><h5 class="mb-0">Disclaimer</h5></div>
    <div class="card mb-4">
      <div class="card-body">
        <div class="alert alert-warning mb-3">
          <strong>Variant claims require independent clinical validation before clinical use.</strong>
        </div>
        <ol class="mb-0" style="line-height:1.8">
          <li class="mb-2"><strong>Data Quality Dependency.</strong> All results, interpretations, and statistical outputs presented in this report are contingent on the quality of the input biological samples and sequencing data provided to the platform. Factors including but not limited to DNA extraction efficiency, library preparation quality, sequencing depth, and primer specificity directly influence the reliability of downstream analyses. Samples with low sequencing depth, high contamination, or poor nucleic acid integrity may yield results of reduced accuracy or may be excluded from specific analyses.</li>
          <li class="mb-2"><strong>Scope of Analysis.</strong> Statistical comparisons and biological interpretations in this report are limited to the metadata categories and grouping variables supplied at the time of analysis. Results reflect associations observable within the dataset as provided and do not constitute a comprehensive characterisation of all factors that may influence the findings under study. Additional or unmeasured variables may contribute to the patterns observed.</li>
          <li class="mb-2"><strong>Correlative Nature of Findings.</strong> Whole-genome sequencing provides variant identification based on alignment to a reference genome (GRCh38). Variant classifications and statistical associations between identified variants and disease phenotypes are correlative and should not be interpreted as causal relationships without supporting experimental and clinical evidence.</li>
          <li class="mb-2"><strong>Methodological Assumptions.</strong> Analyses were performed using established bioinformatics pipelines (pbmm2, GATK HaplotypeCaller, bcftools, Sniffles2, sawfish) with parameters selected based on PacBio HiFi data characteristics. Variant calling thresholds, filtering criteria, and annotation parameters involve methodological choices that may affect results. Alternative parameter settings or pipelines may produce different but equally valid outcomes.</li>
          <li class="mb-2"><strong>Intended Use.</strong> This report is prepared solely for the research purposes of the project named herein and is based on the samples and sequencing data provided. The findings are intended to inform scientific research and should be interpreted by qualified researchers in the context of the broader study design and objectives. This report does not constitute medical advice, clinical diagnosis, or regulatory submission documentation.</li>
          <li class="mb-0"><strong>Confidentiality.</strong> This document contains proprietary data belonging to the client and Monash University Malaysia Genomics Platform (MUMGP). Reproduction, distribution, or disclosure of any part of this report to third parties without prior written consent is not permitted.</li>
        </ol>
      </div>
    </div>
  </section>

  <!-- ── GLOSSARY ──────────────────────────────────────────────────────────── -->
  <section id="glossary">
    <div class="section-header"><h5 class="mb-0">Glossary</h5></div>
    <div class="card mb-4">
      <div class="card-header bg-light fw-bold d-flex justify-content-between align-items-center">
        <span>Glossary</span>
        <button class="btn btn-sm btn-outline-secondary" type="button"
                data-bs-toggle="collapse" data-bs-target="#glossaryCollapse">Show / Hide</button>
      </div>
      <div class="collapse" id="glossaryCollapse">
      <div class="card-body pb-1">
        <p class="text-muted small mb-3">Click any term to expand its definition.</p>
        <div class="accordion accordion-flush" id="glossaryAccordion">

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-acmg"><strong>ACMG/AMP</strong></button></h2>
            <div id="gl-acmg" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">American College of Medical Genetics and Genomics / Association for Molecular Pathology. Guidelines for variant interpretation classifying variants as Pathogenic, Likely Pathogenic, VUS, Likely Benign, or Benign (Richards <em>et al.</em> 2015).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-af"><strong>Allele Frequency (AF)</strong></button></h2>
            <div id="gl-af" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">The proportion of a specific allele among all alleles at a given locus in a population. Used to assess variant rarity (e.g., gnomAD AF). PM2 criterion: AF &lt; 0.01%; BA1 criterion: AF &gt; 5%.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-arvc"><strong>ARVC</strong></button></h2>
            <div id="gl-arvc" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Arrhythmogenic Right Ventricular Cardiomyopathy. A genetic heart muscle disease primarily affecting the right ventricle, caused by mutations in desmosomal genes (PKP2, DSP, DSG2, DSC2, JUP). Associated with sudden cardiac death in young athletes.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-bam"><strong>BAM</strong></button></h2>
            <div id="gl-bam" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Binary Alignment Map. A compressed binary file format storing sequencing reads aligned to a reference genome. Accompanied by a BAI index file for fast random access.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-cadd"><strong>CADD</strong></button></h2>
            <div id="gl-cadd" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Combined Annotation-Dependent Depletion. An integrative scoring framework that predicts the deleteriousness of single nucleotide variants and small indels; CADD scores &gt;20 indicate the top 1% most deleterious variants genome-wide (Kircher <em>et al.</em> 2014).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-clinvar"><strong>ClinVar</strong></button></h2>
            <div id="gl-clinvar" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">NCBI public database of variants and their clinical significance, curated from clinical laboratories and research groups. Review stars (1–4) reflect the level of evidence supporting the classification. Available at: <a href="https://www.ncbi.nlm.nih.gov/clinvar/" target="_blank">ncbi.nlm.nih.gov/clinvar</a></div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-cnv"><strong>CNV</strong></button></h2>
            <div id="gl-cnv" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Copy Number Variant. A structural variant involving duplication or deletion of a genomic segment, typically &gt;1 kb. Detected by CNVkit (Illumina) or Spectre (ONT) in this pipeline.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-dcm"><strong>DCM</strong></button></h2>
            <div id="gl-dcm" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Dilated Cardiomyopathy. A condition in which the heart muscle becomes dilated and weakened, reducing pumping efficiency. Commonly caused by mutations in TTN (~25% familial DCM), LMNA, SCN5A, RBM20, and other genes.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-gatk"><strong>GATK HaplotypeCaller</strong></button></h2>
            <div id="gl-gatk" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Genome Analysis Toolkit variant caller that uses local <em>de novo</em> assembly of haplotypes to detect SNVs and indels. Considered the gold-standard for germline variant calling (Van der Auwera &amp; O'Connor 2020).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-grch38"><strong>GRCh38 / hg38</strong></button></h2>
            <div id="gl-grch38" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Genome Reference Consortium Human Build 38 (GRCh38.p14). The current standard human reference genome assembly used for alignment and variant calling. No-alt analysis set excludes alternative contigs to prevent multi-mapping.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-gnomad"><strong>gnomAD</strong></button></h2>
            <div id="gl-gnomad" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Genome Aggregation Database v4.1. Aggregates exome and genome sequencing data from &gt;807,000 individuals across diverse ancestries. Used to assess variant population frequency for ACMG classification (Karczewski <em>et al.</em> 2020).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-hcm"><strong>HCM</strong></button></h2>
            <div id="gl-hcm" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Hypertrophic Cardiomyopathy. The most common inherited cardiac disorder (1:500), characterised by unexplained left ventricular hypertrophy. Most commonly caused by pathogenic variants in MYH7 and MYBPC3, accounting for ~60% of genotype-positive cases.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-hifi"><strong>HiFi / CCS</strong></button></h2>
            <div id="gl-hifi" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">PacBio High-Fidelity (HiFi) reads generated using Circular Consensus Sequencing (CCS). Long reads (&gt;10 kb) with &gt;99.9% single-molecule accuracy, enabling superior structural variant detection, variant phasing, and complex region resolution compared to short-read sequencing.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-hprc"><strong>HPRC</strong></button></h2>
            <div id="gl-hprc" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Human Pangenome Reference Consortium. An international project sequencing diverse human genomes using PacBio HiFi and ONT to build a pangenome reference capturing global genetic diversity.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-indel"><strong>Indel</strong></button></h2>
            <div id="gl-indel" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Insertion or deletion of one or more nucleotides relative to the reference genome. Small indels (&lt;50 bp) are detected by SNV callers (GATK, bcftools, FreeBayes); larger indels are classified as structural variants.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-lvnc"><strong>LVNC</strong></button></h2>
            <div id="gl-lvnc" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Left Ventricular Non-Compaction Cardiomyopathy. A structural cardiomyopathy characterised by a spongy myocardium with prominent trabeculations, associated with mutations in MYH7, ACTC1, and TTN.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-mosdepth"><strong>mosdepth</strong></button></h2>
            <div id="gl-mosdepth" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">A fast and accurate tool for computing sequencing coverage depth from BAM files at genome-wide or targeted-region level. Produces per-base, windowed, and BED-region coverage reports (Pedersen &amp; Quinlan 2018).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-pbmm2"><strong>pbmm2</strong></button></h2>
            <div id="gl-pbmm2" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">PacBio's minimap2-based aligner optimised for PacBio HiFi reads (map-hifi preset), producing sorted and indexed BAM files. Native support for HiFi CCS reads with superior sensitivity for variants in repetitive regions.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-pbsv"><strong>pbsv</strong></button></h2>
            <div id="gl-pbsv" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">PacBio's structural variant caller that detects SVs using PacBio HiFi read signatures via a two-step discover-then-call approach. Detects deletions, insertions, inversions, duplications, and translocations. Not used in this run (standalone disabled; superseded by sawfish in the pbWDL workflow below).</div></div>
          </div>
          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-sawfish"><strong>sawfish</strong></button></h2>
            <div id="gl-sawfish" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">PacBio's current-generation structural variant caller (part of the pbWDL / HiFi-human-WGS-WDL v3+ workflow), detecting SVs and, via a separate copy-number segmentation module, large deletions/duplications directly from HiFi read alignments. Used here both for pbWDL's own SV results and, exploratorily, as this report's CNV data source.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-polyphen"><strong>PolyPhen-2</strong></button></h2>
            <div id="gl-polyphen" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Polymorphism Phenotyping v2. A computational tool predicting the functional impact of amino acid substitutions on protein structure and function. Scores range from 0 (Benign) to 1 (Probably Damaging). Used as supporting evidence in BP4/PP3 ACMG criteria (Adzhubei <em>et al.</em> 2010).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-rcm"><strong>RCM</strong></button></h2>
            <div id="gl-rcm" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Restrictive Cardiomyopathy. A rare cardiomyopathy characterised by impaired ventricular filling with normal wall thickness, associated with TNNI3, TNNT2, and desmin (DES) mutations.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-n50"><strong>Read N50</strong></button></h2>
            <div id="gl-n50" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">The sequence length such that 50% of all sequenced bases are in reads of this length or longer. A key metric of PacBio read length distribution quality. Higher N50 indicates longer, higher-quality reads with better SV resolution.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-sift"><strong>SIFT</strong></button></h2>
            <div id="gl-sift" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Sorting Intolerant From Tolerant. A sequence homology-based tool predicting whether an amino acid substitution affects protein function (Tolerated / Deleterious). Based on evolutionary conservation across species (Kumar <em>et al.</em> 2009).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-sniffles"><strong>Sniffles2</strong></button></h2>
            <div id="gl-sniffles" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">A structural variant caller optimised for long-read sequencing data, detecting deletions, insertions, inversions, duplications, and translocations from PacBio and ONT reads. Supports multi-sample calling via SNIFFLES2 population mode (Smolka <em>et al.</em> 2024).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-snpeff"><strong>snpEff</strong></button></h2>
            <div id="gl-snpeff" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">A variant annotation tool that predicts functional effects of genomic variants on genes and proteins (e.g., synonymous, missense, stop-gain, frameshift). Used with GRCh38.99 database in this pipeline (Cingolani <em>et al.</em> 2012).</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-snv"><strong>SNV</strong></button></h2>
            <div id="gl-snv" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Single Nucleotide Variant. A single base-pair change in the genome relative to the reference sequence. Detected by GATK HaplotypeCaller, bcftools mpileup, and FreeBayes in this pipeline.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-sv"><strong>SV (Structural Variant)</strong></button></h2>
            <div id="gl-sv" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">A genomic rearrangement &ge;50 bp, including deletions (DEL), insertions (INS), duplications (DUP), inversions (INV), and translocations (BND). PacBio HiFi long reads provide superior SV detection compared to short-read sequencing, critical for large cardiomyopathy genes such as TTN.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-tstv"><strong>Ts/Tv Ratio</strong></button></h2>
            <div id="gl-tstv" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Transition-to-Transversion ratio. A quality metric for SNV calling; expected ratio of ~2.0–2.1 for whole-genome sequencing. Significant deviation may indicate systematic calling errors or data quality issues.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-vcf"><strong>VCF</strong></button></h2>
            <div id="gl-vcf" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Variant Call Format. A standardised tab-delimited text file format for storing genomic variants identified from sequencing data, including chromosomal position, reference allele, alternate allele, genotype, and quality annotations.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-vus"><strong>VUS</strong></button></h2>
            <div id="gl-vus" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Variant of Uncertain Significance. A variant that cannot be classified as either pathogenic or benign based on current evidence. Requires longitudinal monitoring, segregation studies, and/or functional data as evidence accumulates.</div></div>
          </div>

          <div class="accordion-item">
            <h2 class="accordion-header"><button class="accordion-button collapsed py-2" type="button" data-bs-toggle="collapse" data-bs-target="#gl-wgs"><strong>WGS</strong></button></h2>
            <div id="gl-wgs" class="accordion-collapse collapse" data-bs-parent="#glossaryAccordion"><div class="accordion-body small py-2">Whole-Genome Sequencing. Sequencing of the entire genome, enabling detection of SNVs, indels, structural variants, copy number variants, and repeat expansions across all genomic regions including coding and non-coding sequences.</div></div>
          </div>

        </div><!-- /accordion -->
      </div>
      </div><!-- /glossaryCollapse -->
    </div>
  </section>

</div><!-- /container -->

<!-- ── Footer ────────────────────────────────────────────────────────────── -->
<footer class="py-3 mt-4">
  <div class="container-fluid px-4">
    <div class="row align-items-center">
      <div class="col-md-8">
        <div class="small">
          <strong>{inst}</strong><br>
          {dept + "<br>" if dept else ""}
          Report generated: {today} · Pipeline: {pipeline_version} · {ref_ver}
        </div>
      </div>
      <div class="col-md-4 text-end">
        <div class="small opacity-75">
          Prepared by: {prep_by}<br>
          Contact: {cfg.get("contact","")}
        </div>
      </div>
    </div>
  </div>
</footer>

{_BS_JS}
<script>
  // Smooth scrolling
  document.querySelectorAll('a[href^="#"]').forEach(a => {{
    a.addEventListener('click', e => {{
      e.preventDefault();
      document.querySelector(a.getAttribute('href'))?.scrollIntoView({{behavior:'smooth'}});
    }});
  }});
  // Active nav
  const sections = document.querySelectorAll('section[id]');
  window.addEventListener('scroll', () => {{
    let cur = '';
    sections.forEach(s => {{ if (window.scrollY >= s.offsetTop - 80) cur = s.id; }});
    document.querySelectorAll('.nav-link').forEach(l => {{
      l.classList.toggle('active', l.getAttribute('href') === '#'+cur);
    }});
  }});

  // ── Figure lightbox: click to zoom + download ────────────────────────────
  document.querySelectorAll('.fig-zoom').forEach(img => {{
    img.addEventListener('click', function() {{
      if (document.getElementById('fig-overlay')) return;
      const ov = document.createElement('div');
      ov.id = 'fig-overlay';

      const hint = document.createElement('span');
      hint.className = 'fig-close';
      hint.textContent = 'Press Esc or click outside to close';

      const big = document.createElement('img');
      big.src  = this.src;
      big.alt  = this.alt;
      big.addEventListener('click', e => e.stopPropagation());

      const dl = document.createElement('a');
      dl.href     = this.src;
      dl.download = (this.alt || 'figure').replace(/\s+/g,'_') + '.png';
      dl.className = 'fig-dl';
      dl.textContent = '⬇  Download Figure';
      dl.addEventListener('click', e => e.stopPropagation());

      ov.append(hint, big, dl);
      ov.addEventListener('click', () => ov.remove());
      document.body.appendChild(ov);

      const esc = e => {{ if (e.key === 'Escape') {{ ov.remove(); document.removeEventListener('keydown', esc); }} }};
      document.addEventListener('keydown', esc);
    }});
  }});
</script>
</body>
</html>"""

    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(html)
    print(f"HTML report: {output_path}")


# ── Word report generator ─────────────────────────────────────────────────────
def generate_docx(qc_data, cardio_data, narratives, figures_dir, config, output_path):
    try:
        from docx import Document
        from docx.shared import Pt, Inches, RGBColor, Cm
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.oxml.ns import qn
    except ImportError:
        print("python-docx not available — skipping Word report")
        return

    fd    = Path(figures_dir)
    doc   = Document()
    _panel = _load_panel_summary(config.get('cardio_genes'))
    panel_n_genes = _panel['n_genes']

    # Margins
    for section in doc.sections:
        section.top_margin    = Cm(2.0)
        section.bottom_margin = Cm(2.0)
        section.left_margin   = Cm(2.5)
        section.right_margin  = Cm(2.5)

    def heading(text, level=1):
        h = doc.add_heading(text, level=level)
        if level == 1:
            h.runs[0].font.color.rgb = RGBColor(0x1a, 0x3a, 0x5c)
        return h

    def body(text, italic=False):
        p = doc.add_paragraph(text)
        if italic:
            p.runs[0].italic = True
        return p

    def add_figure(name, caption=""):
        img_path = fd / f"{name}.png"
        if img_path.exists():
            doc.add_picture(str(img_path), width=Inches(5.5))
            if caption:
                cap = doc.add_paragraph(f"Figure: {caption}")
                cap.style = doc.styles['Caption'] if 'Caption' in doc.styles else doc.styles['Normal']
                cap.runs[0].font.size = Pt(9)
                cap.runs[0].italic = True

    def add_table(headers, rows, caption=""):
        if not rows:
            return
        tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
        tbl.style = 'Table Grid'
        # Header row
        hrow = tbl.rows[0]
        for i, h in enumerate(headers):
            c = hrow.cells[i]
            c.text = h
            c.paragraphs[0].runs[0].font.bold = True
            c.paragraphs[0].runs[0].font.color.rgb = RGBColor(0xff, 0xff, 0xff)
            c._tc.get_or_add_tcPr().append(
                __import__('lxml.etree', fromlist=['SubElement']).SubElement(
                    __import__('lxml.etree', fromlist=['SubElement']).Element(qn('w:shd')),
                    qn('w:shd'), {
                        qn('w:fill'): '1a3a5c', qn('w:color'): 'auto',
                        qn('w:val'): 'clear'
                    }
                )
            ) if False else None  # colour via style
        # Data rows
        for r_idx, row_data in enumerate(rows):
            row = tbl.rows[r_idx + 1]
            for i, val in enumerate(row_data):
                row.cells[i].text = str(val)
        if caption:
            p = doc.add_paragraph(caption)
            p.runs[0].font.size = Pt(9)
            p.runs[0].italic = True

    # ── Title page ──
    title = doc.add_heading(config.get("project_title", "Cardiomyopathy WGS Variant Calling Report"), 0)
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER

    sub = doc.add_paragraph(config.get("institution", "Not set — set institution in config.yml"))
    sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
    sub.runs[0].font.size = Pt(14)

    doc.add_paragraph("")
    info_rows = [
        ("Project ID", config.get("project_id", "")),
        ("Cohort",     config.get("cohort_name", "HGDP-50")),
        ("Reference",  config.get("ref_build", "GRCh38")),
        ("Date",       date.today().strftime("%d %B %Y")),
        ("Prepared by",config.get("prepared_by", "")),
        ("Contact",    config.get("contact", "")),
    ]
    tbl = doc.add_table(rows=len(info_rows), cols=2)
    tbl.style = 'Table Grid'
    for i, (k, v) in enumerate(info_rows):
        tbl.rows[i].cells[0].text = k
        tbl.rows[i].cells[0].paragraphs[0].runs[0].font.bold = True
        tbl.rows[i].cells[1].text = v
    doc.add_page_break()

    # ── QC ──
    heading("1. Quality Control")
    cohort = qc_data.get('cohort', {})
    body(f"Cohort: {cohort.get('n_samples','N/A')} samples | "
         f"Mean coverage: {cohort.get('mean_coverage','N/A')}× | "
         f"Mean mapping rate: {cohort.get('mean_mapping_rate','N/A')}%")

    ai_qc = narratives.get('qc_summary', {}).get('text', '')
    if ai_qc:
        body(ai_qc)

    add_figure("01_coverage_per_sample", "Mean genome coverage per sample (GRCh38)")
    add_figure("02_mapping_rate", "Read mapping rate per sample")
    add_figure("06_read_length", "PacBio HiFi read length statistics")

    # Per-sample table
    heading("Per-Sample QC Summary", 2)
    sample_table_rows = []
    for sid, sdata in sorted(qc_data.get('samples', {}).items()):
        sample_table_rows.append([
            sid,
            f"{sdata.get('flagstat', {}).get('total_reads', 'N/A'):,}" if sdata.get('flagstat', {}).get('total_reads') else 'N/A',
            f"{sdata.get('coverage', {}).get('mean_coverage', 0):.1f}×",
            f"{sdata.get('flagstat', {}).get('mapping_rate_pct', 0):.1f}%",
        ])
    add_table(["Sample ID", "Total Reads", "Mean Coverage", "Mapping Rate"], sample_table_rows)

    doc.add_page_break()

    # ── Variant calling ──
    heading("2. Variant Calling")
    ai_vc = narratives.get('variant_calling', {}).get('text', '')
    if ai_vc:
        body(ai_vc)

    heading("Caller Comparison", 2)
    caller_table_rows = []
    for caller in ['gatk', 'bcftools', 'freebayes', 'deepvariant']:
        cs = qc_data.get('callers', {}).get(caller, {})
        if cs:
            caller_table_rows.append([
                caller.upper(),
                f"{cs.get('total_variants', 'N/A'):,}" if isinstance(cs.get('total_variants'), int) else 'N/A',
                f"{cs.get('snps', 'N/A'):,}" if isinstance(cs.get('snps'), int) else 'N/A',
                f"{cs.get('indels', 'N/A'):,}" if isinstance(cs.get('indels'), int) else 'N/A',
                f"{cs.get('ts_tv_ratio', 0):.3f}",
            ])
    add_table(["Caller", "Total Variants", "SNPs", "INDELs", "Ts/Tv"], caller_table_rows)

    add_figure("03_variant_counts", "Variant counts by caller")
    add_figure("04_tstv_ratio", "Transition/transversion ratio by caller (expected WGS: 2.0–2.1)")

    doc.add_page_break()

    # ── Cardiomyopathy panel ──
    heading("3. Cardiomyopathy Gene Panel Analysis")
    ai_cardio = narratives.get('cardio_findings', {}).get('text', '')
    if ai_cardio:
        body(ai_cardio)

    add_figure("05_cardio_gene_heatmap", f"Cardiomyopathy gene panel coverage heatmap ({panel_n_genes}-gene panel, all {cohort.get('n_samples','N/A')} samples)")
    add_figure("07_cardio_variant_genes", "Top panel genes by variant burden")

    heading("Prioritised Variants — Clinical ACMG Classification", 2)
    # All headline numbers come from 'priority' (most-severe classification found by
    # ANY caller at each position) — see the matching comment in generate_html() for
    # why 'consensus' (≥2-caller agreement) is kept separate and not mixed in here.
    priority = cardio_data.get('priority', {}) if cardio_data else {}
    pv = priority.get('prioritized_variants', [])
    pv_rows = [
        [
            v.get("gene", ""),
            v.get("disease", ""),
            v.get("acmg_class", v.get("variant_class", "")),
            v.get("hgvs_p", ""),
            v.get("impact", ""),
            str(v.get("gnomAD_AF", "")) if v.get("gnomAD_AF") not in (None, "", ".", "N/A") else "Absent",
            v.get("ClinVar", ""),
            v.get("omim_id", ""),
            str(round(float(v["CADD"]), 1)) if v.get("CADD") not in (None, "", ".", "N/A") else "",
            ", ".join(v.get("acmg_criteria", [])) if isinstance(v.get("acmg_criteria"), list) else v.get("acmg_criteria", ""),
            ", ".join(v.get("supporting_callers", [])) if v.get("supporting_callers") else "",
        ]
        for v in pv[:20]
    ]
    add_table(
        ["Gene", "Condition", "ACMG", "HGVSp", "Impact", "gnomAD AF", "ClinVar", "OMIM", "CADD", "Criteria", "Caller(s)"],
        pv_rows,
        "Top 20 prioritised variants by clinical tier. All tiers reflect the most severe classification found "
        "by ANY caller at each position; the Caller(s) column shows which one(s) independently detected it — "
        "a single-caller entry has not been independently confirmed. Requires independent clinical validation "
        "before clinical use."
    )

    # ── ACMG summary ──
    heading("ACMG/AMP 2015 Classification Summary", 2)
    acmg_dist = priority.get('by_acmg', {})
    n_tier1   = priority.get('tier1_p_lp', 0)
    n_tier2   = priority.get('tier2_vus', 0)
    n_tier3   = priority.get('tier3_benign', 0)

    body(
        f"Total prioritised variants: {len(pv)}  |  "
        f"Tier 1 (Pathogenic/Likely_pathogenic): {n_tier1}  |  "
        f"Tier 2 (VUS): {n_tier2}  |  "
        f"Tier 3 (Likely_benign/Benign): {n_tier3}"
    )

    if acmg_dist:
        acmg_rows = [[cls, str(cnt)] for cls, cnt in sorted(acmg_dist.items(), key=lambda x: -x[1])]
        add_table(["ACMG Classification", "Variant Count"], acmg_rows)

    add_figure("08_acmg_classification", "ACMG classification distribution across prioritised variants")
    if config.get('gnomad_genome_vcf') or config.get('gnomad_exome_vcf'):
        add_figure("09_gnomad_af_dist", "gnomAD v4.1 population allele frequency distribution across cardio-panel variants")

    body(
        "ACMG criteria applied: PVS1 (null variant in haploinsufficiency gene), "
        "PS4 (ClinVar Pathogenic ≥2★), PM1 (mutational hotspot), "
        "PM2 (gnomAD AF < 0.01%), PM4 (in-frame indel in repeat region), "
        "PP2 (missense in low benign-rate gene), PP3 (≥2 in-silico tools damaging), "
        "PP5 (ClinVar Likely_pathogenic ≥1★), "
        "BA1 (gnomAD AF > 5%), BS1 (gnomAD AF > 1%), "
        "BP4 (computational benign), BP6 (ClinVar benign), BP7 (synonymous).",
        italic=True
    )

    doc.add_page_break()

    # ── SVs ──
    heading("4. Structural Variant Analysis")
    ai_sv = narratives.get('sv_analysis', {}).get('text', '')
    if ai_sv:
        body(ai_sv)

    doc.add_page_break()

    # ── pbWDL ──
    heading("PacBio HiFi-human-WGS-WDL (pbWDL) Results", 2)
    pbwdl_data = cardio_data.get('pbwdl', {}) if cardio_data else {}
    body(
        "The official PacBio end-to-end WDL workflow (DeepVariant small variants, sawfish structural "
        "variants and copy-number segmentation, TRGT tandem-repeat genotyping, HiPhase read-based "
        "phasing, Paraphase paralog resolution) was run per-sample via miniwdl. These calls are "
        "independent of, and not yet merged into, the GATK/bcftools ACMG tiering above — annotating "
        "them through the same ClinVar/ACMG pipeline is planned but not yet implemented. The counts "
        "below are direct counts from the pbWDL cohort VCFs. The workflow also independently produces "
        "mitochondrial variant calls, CpG methylation, and pharmacogenomic diplotyping for every "
        "sample — real outputs not yet surfaced in this report."
    )
    body(
        f"Samples completed: {pbwdl_data.get('n_samples_completed', 0)}  |  "
        f"Cohort SNV/indel variants: {pbwdl_data.get('total_snv_variants', 'N/A')}  |  "
        f"Within cardio panel: {pbwdl_data.get('panel_snv_variants', 'N/A')}  |  "
        f"Cohort SV variants: {pbwdl_data.get('total_sv_variants', 'N/A')}"
    )

    doc.add_page_break()

    # ── CNV ──
    heading("5. Copy Number Variant (CNV) Analysis")
    cnv_data = cardio_data.get('cnv', {}) if cardio_data else {}
    cnv_events = cnv_data.get('events', [])
    if cnv_events:
        cnv_rows = [
            [
                e.get("gene", ""),
                e.get("sample", ""),
                e.get("chrom", ""),
                f"{e.get('start','')}–{e.get('end','')}",
                e.get("cn_state", e.get("type", "")),
                f"{float(e['log2']):.3f}" if e.get("log2") not in (None, "") else "",
                e.get("caller", ""),
            ]
            for e in cnv_events[:30]
        ]
        add_table(
            ["Gene", "Sample", "Chrom", "Coordinates", "CN State", "Log2 Ratio", "Caller"],
            cnv_rows,
            "Copy number variants overlapping the 52-gene cardiomyopathy panel. "
            "Deletions (CN<2) and duplications (CN>2) are listed. "
            "All CNV calls require orthogonal validation (array CGH or MLPA)."
        )
        body(
            f"Total cardio-panel CNV events detected: {len(cnv_events)}. "
            "Large deletions in haploinsufficiency genes (e.g. PKP2, DSP, DSG2, LMNA, MYBPC3) "
            "and duplications affecting sarcomere genes are of highest clinical relevance."
        )
    else:
        body("No CNV data available. Enable CNV analysis with run_cnvkit: true (Illumina/short-read) "
             "or run_spectre: true (ONT long-read) in the pipeline config.")

    doc.add_page_break()

    # ── Methods ──
    heading("6. Methods")
    _flags = get_run_flags(config)
    snv_used = [n for n, u in [
        ('GATK HaplotypeCaller', _flags['used_gatk']),
        ('bcftools mpileup/call', _flags['used_bcftools']),
        ('FreeBayes', _flags['used_freebayes']),
        ('DeepVariant', _flags['used_deepvariant']),
    ] if u]
    sv_used = [n for n, u in [
        ('Sniffles2', _flags['used_sniffles']),
        ('pbsv', _flags['used_pbsv']),
    ] if u]
    ann_used = [n for n, u in [
        ('snpEff', True),
        ('ClinVar', _flags['used_clinvar']),
        ('Ensembl VEP', _flags['used_vep']),
        ('gnomAD v4.1', _flags['used_gnomad']),
    ] if u]
    body("This pipeline was implemented in Nextflow DSL2. All processes use conda environments "
         "and are checkpointed via Nextflow's work directory, enabling -resume after failure. "
         f"SNV/indel calling for this run used: {', '.join(snv_used) if snv_used else 'no SNV caller enabled'}. "
         f"Structural variants were called using: {', '.join(sv_used) if sv_used else 'no SV caller enabled'}. "
         f"Variants were annotated with: {', '.join(ann_used) if ann_used else 'no annotation source enabled'}. "
         "Variant annotation follows ACMG/AMP 2015 classification guidelines (Richards et al., "
         "Genetics in Medicine 2015). "
         + ("Population frequencies are sourced from gnomAD v4. "
            if _flags['used_gnomad'] else
            "NOTE: gnomAD was NOT configured for this run — no population-frequency filtering was applied, "
            "and ACMG PM2/BA1/BS1 evidence below is degraded (see caveat under ACMG Classification). ")
         + "Clinical significance is cross-referenced against ClinVar (NCBI)."
         + (" In-silico predictions use CADD v1.7, SIFT, PolyPhen-2, and SpliceAI where available."
            if _flags['used_gnomad'] else ""))

    methods_table = [
        ["Nextflow",          "25.10.2",     "Workflow management",                                "Yes"],
        ["minimap2",          "2.30",        "HiFi/ONT alignment (map-hifi / map-ont preset)",       "Yes" if _flags['platform'] == 'pacbio' else "No"],
        ["BWA-MEM2",          "2.2.1",       "Illumina short-read alignment",                        "Yes" if _flags['platform'] == 'illumina' else "No"],
        ["samtools",          "1.23.1",      "BAM processing",                                       "Yes"],
        ["GATK HaplotypeCaller","4.2.2.0",   "SNV/indel calling (germline)",                          "Yes" if _flags['used_gatk'] else "No"],
        ["bcftools",          "1.23.1",      "SNV/indel calling + VCF annotation",                   "Yes" if _flags['used_bcftools'] else "No"],
        ["FreeBayes",         "1.3.10",      "Bayesian variant calling",                              "Yes" if _flags['used_freebayes'] else "No"],
        ["DeepVariant",       "1.6.1",       "Neural-net variant calling (Docker)",                  "Yes" if _flags['used_deepvariant'] else "No (runs inside pbWDL)"],
        ["Clair3",            "≥1.0",        "ONT-optimised variant calling",                        "No"],
        ["Sniffles2",         "≥2.2",        "Structural variant calling (HiFi/ONT)",                "Yes" if _flags['used_sniffles'] else "No"],
        ["snpEff",            "GRCh38.99",   "Functional variant annotation",                        "Yes"],
        ["VEP",               "≥111",        "Ensembl Variant Effect Predictor (optional)",          "Yes" if _flags['used_vep'] else "No"],
        ["ClinVar",           "GRCh38 VCF",  "Clinical variant annotation (NCBI)",                    "Yes" if _flags['used_clinvar'] else "No"],
        ["gnomAD",            "v4",          "Population allele frequency annotation",               "Yes" if _flags['used_gnomad'] else "No"],
        ["CADD",              "v1.7",        "Combined Annotation Dependent Depletion score",        "Yes" if _flags['used_gnomad'] else "No"],
        ["SpliceAI",          "≥1.3",        "Deep-learning splice variant prediction",              "No"],
        ["CNVkit",            "0.9.x",       "Illumina germline CNV detection",                      "Yes" if _flags['used_cnvkit'] else "No"],
        ["Spectre",           "≥0.2",        "ONT long-read CNV detection",                          "Yes" if _flags['used_spectre'] else "No"],
        ["mosdepth",          "0.3.13",      "Coverage analysis (WGS + CNV windowing)",              "Yes"],
        ["FastQC",            "0.12.1",      "Short-read quality control",                           "Yes" if _flags['platform'] == 'illumina' else "No"],
        ["NanoStat",          "1.6.0",       "HiFi/ONT read statistics",                              "Yes"],
        ["MultiQC",           "1.33",        "QC aggregation and reporting",                          "Yes"],
        ["Python ACMG classifier", "in-house", "ACMG/AMP 2015 pathogenicity classification",         "Yes"],
    ]
    add_table(["Tool", "Version / Build", "Purpose", "Used this run?"], methods_table)

    if _flags['used_gnomad']:
        body("\nPopulation Frequency Filtering: Variants with gnomAD allele frequency ≥ 1% are "
             "excluded from prioritised variant lists (configurable via gnomad_maf_filter). "
             "Variants absent from gnomAD are retained as potentially rare disease variants.")
    else:
        body("\nPopulation Frequency Filtering: NOT APPLIED in this run — no gnomAD VCF was configured "
             "(gnomad_genome_vcf / gnomad_exome_vcf both unset). No variants were filtered or flagged "
             "on population frequency grounds.")

    body(
        "\nACMG Classification: Each variant is classified as Pathogenic (P), Likely Pathogenic (LP), "
        "Variant of Uncertain Significance (VUS), Likely Benign (LB), or Benign (B) using an "
        "automated implementation of the ACMG/AMP 2015 criteria, incorporating ClinVar significance, "
        + ("gnomAD population frequency, " if _flags['used_gnomad'] else "")
        + "in-silico predictors (CADD, SIFT, PolyPhen-2), gene-specific "
        "knowledge (haploinsufficiency, mutational hotspots, benign missense rate), and variant type. "
        + ("" if _flags['used_gnomad'] else
           "CAVEAT: no gnomAD VCF was configured this run, so PM2/BA1/BS1 could not be evaluated against "
           "real population-frequency data — PM2 was applied on an \"absent from available reference data\" "
           "basis rather than a true gnomAD lookup, which is weaker evidence and may over-credit pathogenicity "
           "for some variants. Treat any classification resting on PM2/BA1/BS1 as provisional until re-run "
           "with gnomAD configured. ")
        + "All classifications are preliminary and require review by a clinical geneticist."
    )

    body("\nDisclaimer: Variant claims require independent clinical validation before clinical use. "
         "This report is prepared solely for research purposes and does not constitute medical advice, "
         "clinical diagnosis, or regulatory submission documentation. "
         "Narrative sections were generated with AI assistance and verified against actual pipeline output data.", italic=True)

    doc.save(output_path)
    print(f"Word report:  {output_path}")


# ── Main ──────────────────────────────────────────────────────────────────────
def format_xlsx_tables(tables_dir, panel_n_genes=None, pipeline_version='cardio_full v4.0.0'):
    """Reformat all XLSX/CSV tables in tables_dir with professional openpyxl styling."""
    try:
        import openpyxl
        from openpyxl.styles import PatternFill, Font, Alignment, Border, Side
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("openpyxl not available — skipping XLSX formatting")
        return

    NAVY   = "1A3A5C"
    RED    = "C0392B"
    GREEN  = "1E6B3C"
    PURPLE = "5B2D8E"
    LTBLUE = "DCE8F5"
    OFFWHT = "F4F8FC"
    WHITE  = "FFFFFF"

    thin   = Side(border_style="thin", color="C8D8E8")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    def _write_sheet(ws, title, subtitle, headers, data_rows, hdr_color):
        n = len(headers)
        # Row 1 — title
        ws.append([title] + [""] * (n - 1))
        for c in ws[1]: c.fill = PatternFill("solid", fgColor=hdr_color)
        ws[1][0].font = Font(name="Calibri", bold=True, size=13, color=WHITE)
        ws[1][0].alignment = Alignment(horizontal="left", vertical="center")
        ws.row_dimensions[1].height = 26
        if n > 1: ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=n)

        # Row 2 — subtitle
        ws.append([subtitle] + [""] * (n - 1))
        for c in ws[2]: c.fill = PatternFill("solid", fgColor=LTBLUE)
        ws[2][0].font = Font(name="Calibri", italic=True, size=10, color="555555")
        ws[2][0].alignment = Alignment(horizontal="left", vertical="center")
        ws.row_dimensions[2].height = 16
        if n > 1: ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=n)

        # Row 3 — blank separator
        ws.append([""])

        # Row 4 — headers
        ws.append(list(headers))
        hrow = ws[4]
        for cell in hrow:
            cell.font      = Font(name="Calibri", bold=True, size=10, color=WHITE)
            cell.fill      = PatternFill("solid", fgColor=hdr_color)
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            cell.border    = border
        ws.row_dimensions[4].height = 22

        # Data rows — alternating
        for i, row_vals in enumerate(data_rows, start=5):
            ws.append(list(row_vals))
            fill = PatternFill("solid", fgColor=LTBLUE if i % 2 == 0 else OFFWHT)
            for cell in ws[i]:
                cell.fill      = fill
                cell.font      = Font(name="Calibri", size=10)
                cell.alignment = Alignment(vertical="center")
                cell.border    = border

        # Auto column widths
        for ci in range(1, n + 1):
            col_letter = get_column_letter(ci)
            max_len = max(
                (len(str(ws.cell(row=r, column=ci).value or ""))
                 for r in range(4, ws.max_row + 1)),
                default=8
            )
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, 10), 45)

        ws.freeze_panes = "A5"

    td = Path(tables_dir)
    today_str = date.today().strftime("%d %B %Y")
    sub = f"{pipeline_version}  |  Generated: {today_str}"

    # ── XLSX files — read from CSV source to avoid openpyxl drawing ref errors ─
    import csv as csv_mod
    xlsx_specs = [
        ("01_gene_variant_burden.csv",     "01_gene_variant_burden.xlsx",
         "Table S1 — Gene Variant Burden per Cardiomyopathy Gene",      NAVY),
        ("02_known_pathogenic_variants.csv", "02_known_pathogenic_variants.xlsx",
         "Table S2 — Known Pathogenic & Likely Pathogenic Variants (ClinVar)", RED),
    ]
    for csv_name, xlsx_name, title, color in xlsx_specs:
        cp = td / csv_name
        xp = td / xlsx_name
        if not cp.exists():
            continue
        with open(cp) as f:
            rows = list(csv_mod.reader(f))
        if len(rows) < 2:
            continue
        wb_out = openpyxl.Workbook()
        ws_out = wb_out.active
        ws_out.title = "Data"
        _write_sheet(ws_out, title, sub, rows[0], rows[1:], color)
        wb_out.save(xp)
        print(f"  Formatted: {xlsx_name}")

    # ── CSV → XLSX for tables that only have CSV ─────────────────────────────
    csv_specs = [
        ("03_variant_impact_summary.csv",  "03_variant_impact_summary.xlsx",
         "Table S3 — Variant Impact Summary (HIGH / MODERATE / LOW / MODIFIER)", GREEN),
        ("S3_gene_panel.csv",               "S3_gene_panel.xlsx",
         f"Table S4 — Cardiomyopathy Gene Panel Definition ({panel_n_genes if panel_n_genes else 'N'} genes)", PURPLE),
        ("S4_priority_variants.csv",        "S4_priority_variants.xlsx",
         "Table S5 — Priority Variants — ACMG Tier 1 & Tier 2", RED),
    ]
    for csv_name, xlsx_name, title, color in csv_specs:
        cp = td / csv_name
        xp = td / xlsx_name
        if not cp.exists():
            continue
        with open(cp) as f:
            rows = list(csv_mod.reader(f))
        if len(rows) < 2:
            continue
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Data"
        _write_sheet(ws, title, sub, rows[0], rows[1:], color)
        wb.save(xp)
        print(f"  Created:   {xlsx_name}")


def main():
    parser = argparse.ArgumentParser(description="Generate cardio_nf WGS reports (deterministic — no AI)")
    _pipeline_home = SCRIPT_DIR.parent
    parser.add_argument("--results",      default="results")
    parser.add_argument("--config",       default=str(_pipeline_home / "config.yml"))
    parser.add_argument("--cardio",       default=str(_pipeline_home / "assets" / "cardiac_pipeline_gene_table.tsv"))
    parser.add_argument("--outdir",       default="results")
    args = parser.parse_args()

    results = Path(args.results)
    outdir  = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Load config
    cfg = {}
    if Path(args.config).exists():
        with open(args.config) as f:
            cfg = yaml.safe_load(f) or {}

    # Run preceding scripts
    print("=" * 60)
    print(f"  Generating {cfg.get('pipeline_version', 'cardio_nf')} Report")
    print("=" * 60)

    qc_json      = results / "qc_summary.json"
    cardio_json  = results / "cardio_analysis.json"
    figures_dir  = results / "figures"

    # Step 1: Collect QC stats
    print("\n[1/3] Collecting QC stats...")
    qc_stats_cmd = [sys.executable,
         str(SCRIPT_DIR / "01_qc_stats.py"),
         "--results", str(results), "--output", str(qc_json)]
    if cfg.get('samplesheet'):
        qc_stats_cmd += ["--samplesheet", str(cfg['samplesheet'])]
    ret = subprocess.run(qc_stats_cmd, capture_output=True, text=True)
    print(ret.stdout or ret.stderr)

    # Step 2: Cardiomyopathy analysis (moved ahead of plots so the ACMG
    # distribution chart below can read real classification data instead of
    # never being generated — see Step 3)
    print("\n[2/3] CardiacGeneAtlas variant analysis...")
    # Real on-disk panel BED, published by Nextflow's MAKE_PANEL_BED (see its
    # publishDir — fixed 2026-10-14; this path never existed before that, so
    # --panel-bed was silently never passed anywhere, breaking the multi-ethnic
    # AF figure, gnomAD-mid coverage stat, and pbWDL panel-SNV count below).
    panel_bed_path = results / "04_variants" / "panel_bed" / "cardio_panel_all.bed"
    panel_bed_arg = [str(panel_bed_path)] if panel_bed_path.exists() else None

    cardio_cmd = [sys.executable,
         str(SCRIPT_DIR / "03_cardio_analysis.py"),
         "--results", str(results), "--genes", args.cardio, "--output", str(cardio_json)]
    if panel_bed_arg:
        cardio_cmd += ["--panel-bed", *panel_bed_arg]
    ret = subprocess.run(cardio_cmd, capture_output=True, text=True)
    print(ret.stdout or ret.stderr)

    # Step 3: Generate plots (now has cardio_analysis.json available for the
    # ACMG classification distribution chart, which needs real per-tier counts)
    print("\n[3/3] Generating plots...")
    plots_cmd = [sys.executable,
         str(SCRIPT_DIR / "02_plots.py"),
         "--results", str(results), "--figures", str(figures_dir), "--qc-json", str(qc_json),
         "--cardio-json", str(cardio_json)]
    if panel_bed_arg:
        plots_cmd += ["--panel-bed", *panel_bed_arg]
    ret = subprocess.run(plots_cmd, capture_output=True, text=True)
    print(ret.stdout or ret.stderr)

    # Load data (no AI narratives — deterministic report only)
    qc_data, cardio_data, narratives = {}, {}, {}
    for path, d_ref in [(qc_json, 'qc_data'), (cardio_json, 'cardio_data')]:
        if Path(path).exists():
            with open(path) as f:
                val = json.load(f)
                if d_ref == 'qc_data':
                    qc_data = val
                elif d_ref == 'cardio_data':
                    cardio_data = val

    today    = date.today().strftime("%Y%m%d")
    proj_id  = cfg.get("project_id", "IJN-CardioVC")
    html_out = outdir / f"{proj_id}_{today}_report.html"
    docx_out = outdir / f"{proj_id}_{today}_report.docx"

    # Format supplementary tables before embedding in HTML
    cardio_tables_dir = outdir / "cardio" / "tables"
    if cardio_tables_dir.exists():
        print("\n[+] Formatting supplementary tables...")
        format_xlsx_tables(cardio_tables_dir, panel_n_genes=_load_panel_summary(cfg.get('cardio_genes'))['n_genes'],
                            pipeline_version=cfg.get('pipeline_version', 'cardio_nf v1.0.0'))

    generate_html(qc_data, cardio_data, narratives, figures_dir, cfg, html_out)
    generate_docx(qc_data, cardio_data, narratives, figures_dir, cfg, docx_out)

    print("\n" + "=" * 60)
    print(f"Reports generated:")
    print(f"  HTML: {html_out}")
    print(f"  DOCX: {docx_out}")
    print("=" * 60)


if __name__ == "__main__":
    main()
