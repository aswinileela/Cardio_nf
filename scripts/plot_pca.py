#!/usr/bin/env python3
"""Plot the ancestry PCA produced by 06_popgen.sh (plink2 --pca), using plotly
(the same library as the rest of the pipeline's figures). Writes
10_ancestry_pca.png into the report figures dir.

Colours samples by population if a sample->pop TSV is given (columns:
sample_id, population); otherwise a single-colour scatter.

Usage: python3 plot_pca.py <pca.eigenvec> <figures_dir> [sample_pop.tsv]
"""
import sys, csv
from pathlib import Path

def main():
    eig = sys.argv[1]
    figdir = Path(sys.argv[2]); figdir.mkdir(parents=True, exist_ok=True)
    popmap = {}
    if len(sys.argv) > 3 and Path(sys.argv[3]).exists():
        with open(sys.argv[3]) as f:
            for r in csv.DictReader(f, delimiter='\t'):
                popmap[r.get('sample_id') or r.get('IID')] = r.get('population', 'NA')
    try:
        import plotly.graph_objects as go
    except Exception as e:
        print(f"plotly unavailable ({e}) — skipping PCA plot"); return

    ids, pc1, pc2 = [], [], []
    with open(eig) as f:
        header = f.readline().lstrip('#').split()
        iid_i = header.index('IID') if 'IID' in header else 0
        pc1_i = header.index('PC1') if 'PC1' in header else iid_i + 1
        pc2_i = header.index('PC2') if 'PC2' in header else pc1_i + 1
        for line in f:
            p = line.split()
            if len(p) <= pc2_i:
                continue
            ids.append(p[iid_i]); pc1.append(float(p[pc1_i])); pc2.append(float(p[pc2_i]))
    if not ids:
        print("no PCA rows — skipping plot"); return

    fig = go.Figure()
    if popmap:
        pops = sorted(set(popmap.get(i, 'NA') for i in ids))
        for pop in pops:
            idx = [j for j, i in enumerate(ids) if popmap.get(i, 'NA') == pop]
            fig.add_trace(go.Scatter(
                x=[pc1[j] for j in idx], y=[pc2[j] for j in idx],
                mode='markers', name=pop,
                text=[ids[j] for j in idx],
                marker=dict(size=11, line=dict(width=0.5, color='white'))))
    else:
        fig.add_trace(go.Scatter(
            x=pc1, y=pc2, mode='markers', text=ids,
            marker=dict(size=11, color='#2c6ea5', line=dict(width=0.5, color='white'))))
    fig.update_layout(
        title=f'Ancestry PCA — {len(ids)} samples (population structure)',
        xaxis_title='PC1', yaxis_title='PC2',
        template='plotly_white', height=520, width=760,
        showlegend=bool(popmap))
    out = figdir / '10_ancestry_pca.png'
    try:
        fig.write_image(str(out))          # needs kaleido
        print(f"wrote {out}")
    except Exception as e:
        # fallback: write an interactive HTML if static export unavailable
        fig.write_html(str(out.with_suffix('.html')))
        print(f"static export failed ({e}); wrote {out.with_suffix('.html')}")

if __name__ == '__main__':
    main()
