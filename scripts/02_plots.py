#!/usr/bin/env python3
"""
02_plots.py — Generate all plots for the HTML/Word report
Produces: coverage dist, read length, variant counts, Ts/Tv, cardio panel coverage
All figures saved as PNG + interactive Plotly HTML
"""
import json
import sys
from pathlib import Path

try:
    import pandas as pd
    import numpy as np
    import plotly.graph_objects as go
    import plotly.express as px
    from plotly.subplots import make_subplots
    PLOTLY_OK = True
except ImportError:
    PLOTLY_OK = False


def _save_fig(fig, outdir, name, width=1000, height=500):
    """Save figure as both PNG and interactive HTML."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    html_path = outdir / f"{name}.html"
    fig.write_html(str(html_path), include_plotlyjs='cdn')
    try:
        import kaleido  # noqa: F401
        fig.write_image(str(outdir / f"{name}.png"), width=width, height=height, scale=2)
    except Exception:
        # Fallback: export via orca or skip PNG
        try:
            fig.write_image(str(outdir / f"{name}.png"), width=width, height=height)
        except Exception:
            pass


CARDIO_COLORS = {
    'HCM':  '#e53e3e',   # red
    'DCM':  '#3182ce',   # blue
    'ARVC': '#d69e2e',   # amber
    'LVNC': '#38a169',   # green
    'RCM':  '#805ad5',   # purple
    'CORE': '#2d3748',
}


def plot_coverage_distribution(qc_data, outdir):
    """Box plot of per-sample coverage."""
    if not PLOTLY_OK: return
    samples = qc_data.get('samples', {})
    if not samples: return

    sids     = sorted(samples.keys())
    means    = [samples[s].get('coverage', {}).get('mean_coverage', 0) for s in sids]
    min_cov  = 10  # threshold line

    fig = go.Figure()
    fig.add_trace(go.Bar(
        x=sids, y=means,
        name='Mean Coverage',
        marker_color=['#e53e3e' if m < min_cov else '#3182ce' for m in means],
        text=[f'{m:.1f}x' for m in means],
        textposition='outside',
    ))
    fig.add_hline(y=min_cov, line_dash='dash', line_color='red',
                  annotation_text=f'Min threshold ({min_cov}x)', annotation_position='top right')
    fig.update_layout(
        title='Mean Genome Coverage per Sample (GRCh38)',
        xaxis_title='Sample', yaxis_title='Mean Coverage (x)',
        xaxis_tickangle=-45, height=500,
        template='plotly_white', font=dict(size=11),
    )
    _save_fig(fig, outdir, "01_coverage_per_sample")


def plot_mapping_rate(qc_data, outdir):
    """Bar chart of mapping rates per sample."""
    if not PLOTLY_OK: return
    samples = qc_data.get('samples', {})
    if not samples: return

    sids  = sorted(samples.keys())
    rates = [samples[s].get('flagstat', {}).get('mapping_rate_pct', 0) for s in sids]

    fig = go.Figure(go.Bar(
        x=sids, y=rates,
        marker_color=['#e53e3e' if r < 90 else '#38a169' for r in rates],
        text=[f'{r:.1f}%' for r in rates],
        textposition='outside',
    ))
    fig.add_hline(y=90, line_dash='dash', line_color='orange',
                  annotation_text='90% threshold')
    fig.update_layout(
        title='Read Mapping Rate per Sample',
        xaxis_title='Sample', yaxis_title='Mapping Rate (%)',
        xaxis_tickangle=-45, height=500,
        yaxis_range=[0, 102], template='plotly_white',
    )
    _save_fig(fig, outdir, "02_mapping_rate")


def plot_variant_counts(qc_data, outdir):
    """Grouped bar: SNPs + INDELs per caller."""
    if not PLOTLY_OK: return
    callers_data = qc_data.get('callers', {})
    if not callers_data: return

    callers = list(callers_data.keys())
    snps    = [callers_data[c].get('snps', 0)   for c in callers]
    indels  = [callers_data[c].get('indels', 0) for c in callers]

    fig = go.Figure(data=[
        go.Bar(name='SNPs',   x=callers, y=snps,   marker_color='#3182ce',
               text=snps,   textposition='outside'),
        go.Bar(name='INDELs', x=callers, y=indels, marker_color='#38a169',
               text=indels, textposition='outside'),
    ])
    fig.update_layout(
        barmode='group',
        title='Variant Counts by Caller',
        xaxis_title='Caller', yaxis_title='Number of Variants',
        height=450, template='plotly_white',
    )
    _save_fig(fig, outdir, "03_variant_counts")


def plot_tstv_ratio(qc_data, outdir):
    """Ts/Tv ratio per caller — expected 2.0–2.1 for WGS."""
    if not PLOTLY_OK: return
    callers_data = qc_data.get('callers', {})
    if not callers_data: return

    callers = list(callers_data.keys())
    tstv    = [callers_data[c].get('ts_tv_ratio', 0) for c in callers]
    colors  = ['#38a169' if 1.8 <= v <= 2.3 else '#e53e3e' for v in tstv]

    fig = go.Figure(go.Bar(
        x=callers, y=tstv,
        marker_color=colors,
        text=[f'{v:.3f}' for v in tstv],
        textposition='outside',
    ))
    fig.add_hline(y=2.0, line_dash='dash', line_color='green',
                  annotation_text='Expected WGS Ts/Tv (2.0–2.1)')
    fig.add_hrect(y0=1.8, y1=2.3, fillcolor='green', opacity=0.08,
                  line_width=0, annotation_text='Acceptable range')
    fig.update_layout(
        title='Transition/Transversion (Ts/Tv) Ratio per Caller',
        xaxis_title='Caller', yaxis_title='Ts/Tv Ratio',
        height=400, template='plotly_white',
    )
    _save_fig(fig, outdir, "04_tstv_ratio")


def plot_cardio_gene_coverage(results_dir, outdir, valid_samples=None):
    """Heatmap of coverage per sample per cardiomyopathy gene."""
    if not PLOTLY_OK: return
    results = Path(results_dir)
    # Per-gene coverage lives in mosdepth's *.regions.bed.gz (one row per BED entry:
    # chrom, start, end, name="GENE|disease|panel", mean_coverage) — NOT in
    # *.mosdepth.summary.txt, which only has per-chromosome + "{chrom}_region"
    # aggregate rows with plain chromosome names (no "|", no gene info at all).
    # Confirmed 2026-08-05: the old code read summary.txt and checked for "|" in
    # the chrom column, which can never match — silently produced an all-empty
    # heatmap (correct file path, wrong file within it) despite no error anywhere.
    panel_files = list(results.glob("03_coverage/panel/*.panel.regions.bed.gz"))
    if not panel_files: return

    import gzip
    data = {}
    for f in panel_files:
        sample_id = f.name.split('.panel')[0]
        # Filter stale/excluded-sample leftovers (e.g. HG01928, excluded months ago
        # for a corrupt BAM but its old coverage files were never cleaned up) —
        # same class of bug fixed in 01_qc_stats.py's collect_all_stats() for the
        # cohort sample count; confirmed 2026-08-05 this glob wasn't filtered the
        # same way, so the excluded sample was still showing up as a 10th row here.
        if valid_samples is not None and sample_id not in valid_samples:
            continue
        data[sample_id] = {}
        try:
            with gzip.open(f, 'rt') as bedf:
                for line in bedf:
                    parts = line.rstrip('\n').split('\t')
                    if len(parts) < 5:
                        continue
                    name = parts[3]
                    if '|' in name:
                        gene = name.split('|')[0]
                        data[sample_id][gene] = float(parts[4])
        except Exception:
            pass

    if not data: return

    all_genes = sorted(set(g for s in data.values() for g in s.keys()))
    all_samples = sorted(data.keys())

    matrix = [[data[s].get(g, 0) for g in all_genes] for s in all_samples]

    fig = go.Figure(go.Heatmap(
        z=matrix,
        x=all_genes,
        y=all_samples,
        colorscale='Blues',
        zmin=0, zmax=60,
        colorbar=dict(title='Coverage (x)'),
        hovertemplate='Sample: %{y}<br>Gene: %{x}<br>Coverage: %{z:.1f}x<extra></extra>',
    ))
    fig.add_shape(type='line', x0=-0.5, x1=len(all_genes)-0.5, y0=-0.5, y1=len(all_samples)-0.5,
                  line=dict(width=0))

    fig.update_layout(
        title='Cardiomyopathy Gene Panel Coverage Heatmap',
        xaxis_title='Gene', yaxis_title='Sample',
        xaxis_tickangle=-45,
        height=max(400, len(all_samples) * 15 + 150),
        template='plotly_white',
    )
    _save_fig(fig, outdir, "05_cardio_gene_heatmap", height=max(500, len(all_samples)*15+200))


def plot_read_length_dist(qc_data, outdir):
    """Violin / summary of read length across samples."""
    if not PLOTLY_OK: return
    samples = qc_data.get('samples', {})
    if not samples: return

    sids   = sorted(samples.keys())
    n50s   = [samples[s].get('nanostat', {}).get('read_n50_(bp)', 0) for s in sids]
    means  = [samples[s].get('nanostat', {}).get('mean_read_length', 0) for s in sids]

    fig = make_subplots(rows=1, cols=2, subplot_titles=['Mean Read Length', 'Read N50'])

    fig.add_trace(go.Bar(x=sids, y=means, name='Mean Length',
                         marker_color='#805ad5'), row=1, col=1)
    fig.add_trace(go.Bar(x=sids, y=n50s,  name='N50',
                         marker_color='#d69e2e'), row=1, col=2)

    fig.update_xaxes(tickangle=-45)
    fig.update_layout(
        title='PacBio HiFi Read Length Statistics',
        height=450, template='plotly_white', showlegend=True,
    )
    _save_fig(fig, outdir, "06_read_length")


def plot_cardio_variant_summary(results_dir, outdir):
    """Stacked bar: variant classes per cardiomyopathy condition."""
    if not PLOTLY_OK: return
    results = Path(results_dir)

    # Try to load cardio TSV files from any caller
    cardio_files = list(results.glob("04_variants/*/cardio/*.cardio_extended.tsv"))
    if not cardio_files: return

    gene_counts = {}
    try:
        for tsv in cardio_files:
            with open(tsv) as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 8:
                        ann = parts[7]
                        # Parse snpEff ANN field: ANN=allele|effect|impact|gene|...
                        for a in ann.split(','):
                            fields = a.split('|')
                            if len(fields) >= 4:
                                gene = fields[3]
                                if gene:
                                    gene_counts[gene] = gene_counts.get(gene, 0) + 1
    except Exception:
        return

    if not gene_counts: return

    top_genes = sorted(gene_counts, key=lambda g: gene_counts[g], reverse=True)[:25]
    counts = [gene_counts[g] for g in top_genes]

    fig = go.Figure(go.Bar(
        x=top_genes,
        y=counts,
        marker_color='#e53e3e',
        text=counts,
        textposition='outside',
    ))
    fig.update_layout(
        title='Top Cardiomyopathy Genes by Variant Count',
        xaxis_title='Gene', yaxis_title='Number of Variants',
        xaxis_tickangle=-45, height=450,
        template='plotly_white',
    )
    _save_fig(fig, outdir, "07_cardio_variant_genes")


def plot_acmg_distribution(cardio_json, outdir):
    """Bar chart of ACMG classification distribution (Pathogenic..Benign).

    Uses cardio_analysis.json's 'priority' summary — the same any-caller,
    most-severe-classification-wins union that drives every other headline
    number in the report (see 03_cardio_analysis.py), so this chart is
    consistent with the hero Tier 1/2/3 counts and the ACMG distribution
    table right above it, not a separately-computed number.
    """
    if not PLOTLY_OK: return
    if not cardio_json or not Path(cardio_json).exists(): return

    try:
        with open(cardio_json) as f:
            cardio_data = json.load(f)
    except Exception:
        return

    by_acmg = cardio_data.get('priority', {}).get('by_acmg', {})
    if not by_acmg: return

    order = ['Pathogenic', 'Likely_pathogenic', 'VUS', 'Likely_benign', 'Benign']
    colors = {'Pathogenic': '#c0392b', 'Likely_pathogenic': '#e67e22',
              'VUS': '#95a5a6', 'Likely_benign': '#3498db', 'Benign': '#27ae60'}
    classes = [c for c in order if by_acmg.get(c, 0) > 0]
    counts = [by_acmg[c] for c in classes]
    bar_colors = [colors.get(c, '#7f8c8d') for c in classes]
    labels = [c.replace('_', ' ') for c in classes]

    fig = go.Figure(go.Bar(
        x=labels,
        y=counts,
        marker_color=bar_colors,
        text=counts,
        textposition='outside',
    ))
    fig.update_layout(
        title='ACMG/AMP Classification Distribution',
        xaxis_title='Classification', yaxis_title='Number of Variants',
        height=400, template='plotly_white',
    )
    _save_fig(fig, outdir, "08_acmg_classification")


def plot_gnomad_af_distribution(results_dir, outdir):
    """Histogram of gnomAD v4.1 population allele frequencies across cardio-panel
    variants (deduped across callers by chrom:pos:ref:alt). Buckets by rarity with
    an explicit 'Absent' bar for variants not in gnomAD (which the ACMG classifier
    treats as PM2-supporting). Reads the gnomAD_AF column from the per-caller ACMG
    TSVs. Skips (leaving the report placeholder) if no variant has a real gnomAD AF
    — i.e. when no gnomAD VCF was configured — rather than drawing an all-'Absent'
    chart that would misrepresent the data."""
    if not PLOTLY_OK: return
    import csv as _csv
    results = Path(results_dir)
    acmg_files = list(results.glob("04_variants/*/acmg/*.acmg.tsv"))
    if not acmg_files: return

    seen = {}  # (chrom,pos,ref,alt) -> af float, or None if absent from gnomAD
    for f in acmg_files:
        try:
            with open(f) as fh:
                for row in _csv.DictReader(fh, delimiter='\t'):
                    key = (row.get('chrom'), row.get('pos'), row.get('ref'), row.get('alt'))
                    raw = (row.get('gnomAD_AF') or '').strip()
                    af = None
                    if raw not in ('', '.', 'NA', 'N/A'):
                        try: af = float(raw)
                        except ValueError: af = None
                    # prefer a populated AF if the same variant is absent in another caller
                    if key not in seen or (seen[key] is None and af is not None):
                        seen[key] = af
        except Exception:
            continue
    if not seen: return

    labels = ['Absent', '<0.001%', '0.001–0.01%', '0.01–0.1%', '0.1–1%', '≥1%']
    counts = [0] * 6
    for af in seen.values():
        if   af is None: counts[0] += 1
        elif af < 1e-5:  counts[1] += 1
        elif af < 1e-4:  counts[2] += 1
        elif af < 1e-3:  counts[3] += 1
        elif af < 1e-2:  counts[4] += 1
        else:            counts[5] += 1

    n_present = sum(counts[1:])
    if n_present == 0:
        # No real gnomAD frequencies (no gnomAD VCF configured) — leave the
        # report placeholder instead of a misleading all-'Absent' bar.
        return

    colors = ['#7f8c8d', '#c0392b', '#e67e22', '#f1c40f', '#3498db', '#27ae60']
    fig = go.Figure(go.Bar(
        x=labels, y=counts, marker_color=colors,
        text=counts, textposition='outside',
    ))
    fig.update_layout(
        title=(f'gnomAD v4.1 Population Allele Frequency Distribution '
               f'({len(seen)} unique panel variants — {n_present} in gnomAD, {counts[0]} absent)'),
        xaxis_title='gnomAD global allele frequency', yaxis_title='Number of variants',
        height=430, template='plotly_white',
    )
    _save_fig(fig, outdir, "09_gnomad_af_dist")


def plot_multiethnic_af(results_dir, panel_bed, outdir):
    """Bar chart: how many panel variants have a real gnomAD v4.1 allele frequency
    per ancestry group (bcftools cohort VCF, genome-wide caller, within the panel
    BED). Backs the report's 'ancestry-specific frequencies are queried for every
    panel variant' claim with an actual per-population number instead of leaving
    it as prose — mirrors the fix already applied to the report text itself.
    Middle Eastern (mid) is highlighted since it's the clinically relevant
    reference population for this cohort."""
    if not PLOTLY_OK: return
    if not panel_bed or not Path(panel_bed).exists(): return
    vcf = Path(results_dir) / "04_variants" / "bcftools" / "annotated" / "cohort.bcftools.gnomad.vcf.gz"
    if not vcf.exists(): return

    import subprocess
    pops = [('mid', 'Middle Eastern'), ('sas', 'South Asian'), ('afr', 'African'),
            ('eas', 'East Asian'), ('nfe', 'European'), ('amr', 'Latino/Admixed American'),
            ('asj', 'Ashkenazi Jewish')]
    counts = []
    for code, _label in pops:
        try:
            proc = subprocess.run(
                ['bcftools', 'view', '-H', '-R', str(panel_bed),
                 '-i', f'INFO/gnomAD_AF_{code}!="."', str(vcf)],
                capture_output=True, text=True, timeout=120,
            )
            counts.append(sum(1 for line in proc.stdout.splitlines() if line))
        except Exception:
            counts.append(0)

    if sum(counts) == 0:
        return  # gnomAD not configured for this run — no misleading all-zero chart

    labels = [lbl for _c, lbl in pops]
    colors = ['#e53e3e' if code == 'mid' else '#3182ce' for code, _l in pops]
    fig = go.Figure(go.Bar(
        x=labels, y=counts, marker_color=colors,
        text=counts, textposition='outside',
    ))
    fig.update_layout(
        title='Panel Variants with a Real Ancestry-Specific gnomAD v4.1 Frequency',
        xaxis_title='gnomAD v4.1 population', yaxis_title='Number of panel variants',
        height=430, template='plotly_white',
        annotations=[dict(
            text="Middle Eastern (red) — highlighted as the configured reference population for this cohort",
            xref='paper', yref='paper', x=0.5, y=1.12, showarrow=False,
            font=dict(size=11, color='#666'),
        )],
    )
    _save_fig(fig, outdir, "11_multiethnic_af")


def plot_prs_summary(results_dir, outdir):
    """Heatmap of per-sample polygenic risk scores (PRS), one column per PGS
    Catalog score, shown as in-cohort z-scores (diverging blue-white-red —
    negative/below-cohort-mean in blue, positive/above-mean in red). This is a
    relative-within-this-run view only (see the report's own caveat text for why:
    n<50, in-cohort allele frequencies, not a population-calibrated percentile)."""
    if not PLOTLY_OK: return
    import math
    popgen_dir = Path(results_dir) / "06_popgen"
    score_files = sorted(popgen_dir.glob("prs_*.sscore"))
    if not score_files: return

    traits, samples_set = [], set()
    per_trait_vals = {}
    for f in score_files:
        trait = f.stem.replace("prs_", "").replace("_hmPOS_GRCh38", "")
        rows = []
        try:
            with open(f) as fh:
                header = fh.readline().strip().split("\t")
                if "#IID" not in header or "SCORE1_SUM" not in header:
                    continue
                iid_i, sum_i = header.index("#IID"), header.index("SCORE1_SUM")
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) <= max(iid_i, sum_i):
                        continue
                    rows.append((parts[iid_i], float(parts[sum_i])))
        except Exception:
            continue
        if not rows:
            continue
        traits.append(trait)
        per_trait_vals[trait] = dict(rows)
        samples_set |= {s for s, _ in rows}

    if not traits or not samples_set:
        return

    samples = sorted(samples_set)
    z_matrix = []  # rows = samples, cols = traits
    for s in samples:
        row = []
        for t in traits:
            vals = list(per_trait_vals[t].values())
            mean = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / len(vals)) if len(vals) > 1 else 0
            v = per_trait_vals[t].get(s)
            row.append((v - mean) / sd if (v is not None and sd > 0) else 0.0)
        z_matrix.append(row)

    zmax = max(1.0, max(abs(v) for row in z_matrix for v in row))
    fig = go.Figure(go.Heatmap(
        z=z_matrix, x=traits, y=samples,
        colorscale=[[0, '#2a78d6'], [0.5, '#f0efec'], [1, '#e34948']],
        zmid=0, zmin=-zmax, zmax=zmax,
        text=[[f"{v:+.2f}" for v in row] for row in z_matrix],
        texttemplate="%{text}", textfont=dict(size=11),
        colorbar=dict(title="in-cohort<br>z-score"),
    ))
    fig.update_layout(
        title=(f'Polygenic Risk Scores — In-Cohort Z-Scores ({len(samples)} samples × '
               f'{len(traits)} PGS Catalog scores)'),
        xaxis_title='PGS Catalog score', yaxis_title='Sample',
        height=max(400, 60 + len(samples) * 32), template='plotly_white',
    )
    _save_fig(fig, outdir, "10_prs_summary")


def main(results_dir, figures_dir, qc_json=None, cardio_json=None, panel_bed=None):
    figures_dir = Path(figures_dir)
    figures_dir.mkdir(parents=True, exist_ok=True)

    if not PLOTLY_OK:
        print("WARNING: plotly not available — skipping plots")
        return {}

    # Load QC stats
    qc_data = {}
    if qc_json and Path(qc_json).exists():
        with open(qc_json) as f:
            qc_data = json.load(f)

    print("Generating plots...")
    plot_coverage_distribution(qc_data, figures_dir)
    print("  01 coverage per sample")
    plot_mapping_rate(qc_data, figures_dir)
    print("  02 mapping rate")
    plot_variant_counts(qc_data, figures_dir)
    print("  03 variant counts")
    plot_tstv_ratio(qc_data, figures_dir)
    print("  04 Ts/Tv ratio")
    plot_cardio_gene_coverage(results_dir, figures_dir, valid_samples=set(qc_data.get('samples', {}).keys()) or None)
    print("  05 cardiomyopathy gene heatmap")
    plot_read_length_dist(qc_data, figures_dir)
    print("  06 read length distribution")
    plot_cardio_variant_summary(results_dir, figures_dir)
    print("  07 cardiomyopathy variant summary")
    plot_acmg_distribution(cardio_json, figures_dir)
    print("  08 ACMG classification distribution")
    plot_gnomad_af_distribution(results_dir, figures_dir)
    print("  09 gnomAD AF distribution")
    plot_prs_summary(results_dir, figures_dir)
    print("  10 PRS summary")
    plot_multiethnic_af(results_dir, panel_bed, figures_dir)
    print("  11 multi-ethnic AF coverage")

    print(f"All plots saved to: {figures_dir}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--results",  default="results")
    parser.add_argument("--figures",  default="results/figures")
    parser.add_argument("--qc-json",  default="results/qc_summary.json")
    parser.add_argument("--cardio-json", default=None,
                         help="cardio_analysis.json — enables the ACMG classification distribution chart")
    parser.add_argument("--panel-bed", default=None,
                         help="gene panel BED — enables the multi-ethnic AF coverage chart")
    args = parser.parse_args()
    main(args.results, args.figures, args.qc_json, args.cardio_json, args.panel_bed)
