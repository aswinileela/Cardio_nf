#!/usr/bin/env python3
"""
01_qc_stats.py — Aggregate QC metrics from all pipeline outputs
Collects: NanoStat, flagstat, mosdepth, VCF stats, coverage per sample
Outputs:  qc_summary.json  (used by report script)
"""
import json
import re
import csv
import sys
import subprocess
from pathlib import Path
from collections import defaultdict


def parse_nanostat(filepath):
    """Parse NanoStat output into dict."""
    stats = {}
    try:
        with open(filepath) as f:
            for line in f:
                line = line.strip()
                if ':' not in line:
                    continue
                key, val = line.split(':', 1)
                key = key.strip().replace(' ', '_').lower()
                parts = val.strip().split()
                if not parts:
                    continue
                val_str = parts[0].replace(',', '')
                try:
                    stats[key] = float(val_str)
                except ValueError:
                    stats[key] = val_str
        # normalise N50 key: NanoStat writes "Read length N50" → read_length_n50
        if 'read_length_n50' in stats and 'read_n50_(bp)' not in stats:
            stats['read_n50_(bp)'] = stats['read_length_n50']
        if 'mean_read_length' not in stats and 'mean_read_length:' in stats:
            stats['mean_read_length'] = stats.pop('mean_read_length:')
    except Exception as e:
        stats['parse_error'] = str(e)
    return stats


def parse_flagstat(filepath):
    """Parse samtools flagstat."""
    stats = {}
    patterns = {
        'total_reads': r'^(\d+) \+ (\d+) in total',
        'mapped_reads': r'^(\d+) \+ (\d+) mapped \((.+?)\)',
        'duplicates': r'^(\d+) \+ (\d+) duplicates',
        'properly_paired': r'^(\d+) \+ (\d+) properly paired',
    }
    try:
        with open(filepath) as f:
            text = f.read()
        for key, pat in patterns.items():
            m = re.search(pat, text, re.MULTILINE)
            if m:
                stats[key] = int(m.group(1))
        # Compute mapping rate
        if 'total_reads' in stats and stats['total_reads'] > 0:
            stats['mapping_rate_pct'] = round(
                stats.get('mapped_reads', 0) / stats['total_reads'] * 100, 2
            )
    except Exception as e:
        stats['parse_error'] = str(e)
    return stats


def parse_mosdepth_summary(filepath):
    """Parse mosdepth summary file."""
    stats = {}
    try:
        with open(filepath) as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                if row.get('chrom', '').lower() in ('total', 'genome', 'all'):
                    stats['mean_coverage'] = float(row.get('mean', 0))
                    stats['min_coverage']  = float(row.get('min', 0))
                    stats['max_coverage']  = float(row.get('max', 0))
                    break
            # If no genome row, use first row
            if not stats:
                f.seek(0)
                reader2 = csv.DictReader(f, delimiter='\t')
                rows = list(reader2)
                if rows:
                    row = rows[0]
                    stats['mean_coverage'] = float(row.get('mean', 0))
    except Exception as e:
        stats['parse_error'] = str(e)
    return stats


def _parse_bcftools_stats_lines(lines):
    """Shared SN/TSTV parser — consumes any iterable of bcftools-stats text lines."""
    stats = {
        'total_variants': 0,
        'snps': 0,
        'indels': 0,
        'mnps': 0,
        'ts_tv_ratio': 0.0,
    }
    for line in lines:
        if line.startswith('SN'):
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                key = parts[2].rstrip(':')
                val = parts[3]
                if 'number of SNPs' in key:
                    stats['snps'] = int(val)
                elif 'number of indels' in key:
                    stats['indels'] = int(val)
                elif 'number of MNPs' in key:
                    stats['mnps'] = int(val)
                elif 'number of records' in key:
                    stats['total_variants'] = int(val)
        elif line.startswith('TSTV'):
            parts = line.strip().split('\t')
            if len(parts) >= 5:
                try:
                    stats['ts_tv_ratio'] = float(parts[4])
                except ValueError:
                    pass
    return stats


def parse_bcftools_stats(filepath):
    """Parse a bcftools-stats output file."""
    try:
        with open(filepath) as f:
            return _parse_bcftools_stats_lines(f)
    except Exception as e:
        return {'total_variants': 0, 'snps': 0, 'indels': 0, 'mnps': 0,
                'ts_tv_ratio': 0.0, 'parse_error': str(e)}


def compute_panel_bcftools_stats(vcf_path):
    """Run `bcftools stats` live against a VCF and parse the output.

    Used specifically for bcftools' entry in the cross-caller comparison (see
    collect_all_stats below) — bcftools is the one caller that stays genome-wide
    by design (needed for population genetics), so its own stats/*.bcftools.stats.txt
    reflects ~15M genome-wide records while GATK/FreeBayes/DeepVariant are panel-
    restricted at calling time (~40K records each). Confirmed 2026-10-14: comparing
    those directly produced a "Variant Counts by Caller" chart with bcftools~400x
    taller than the other three bars (visually and conceptually meaningless — not a
    real caller-performance difference, just an apples-to-genome-wide-oranges bug).
    This computes bcftools' stats from the same panel-restricted VCF the other three
    callers are already scoped to, so the comparison is apples-to-apples.
    """
    try:
        proc = subprocess.run(['bcftools', 'stats', str(vcf_path)],
                               capture_output=True, text=True, check=True)
        return _parse_bcftools_stats_lines(proc.stdout.splitlines(keepends=True))
    except Exception as e:
        return {'total_variants': 0, 'snps': 0, 'indels': 0, 'mnps': 0,
                'ts_tv_ratio': 0.0, 'parse_error': str(e)}


def load_samplesheet_ids(samplesheet_path):
    """Return the set of sample_ids in the current samplesheet, or None if unavailable.

    Without this filter, stale/orphaned QC files left over from excluded samples
    (e.g. a sample dropped for a corrupt BAM) get silently counted as active
    samples in the cohort summary — confirmed 2026-07-26: a leftover
    HG01928.nanostat.txt from before its 2026-05-08 exclusion inflated
    'n_samples' from 9 to 10 in the report, months after exclusion.
    """
    if not samplesheet_path:
        return None
    p = Path(samplesheet_path)
    if not p.exists():
        return None
    ids = set()
    with open(p) as f:
        for row in csv.DictReader(f):
            sid = row.get('sample_id') or row.get('sample')
            if sid:
                ids.add(sid.strip())
    return ids or None


def collect_all_stats(results_dir, samplesheet_path=None):
    """Walk results directory and collect all stats."""
    results = Path(results_dir)
    summary = {
        'samples': {},
        'callers': {},
        'cohort': {},
    }
    valid_ids = load_samplesheet_ids(samplesheet_path)

    def in_cohort(sample_id):
        return valid_ids is None or sample_id in valid_ids

    # Per-sample QC
    for nanostat_file in sorted(results.glob("01_qc/nanostat/*.nanostat.txt")):
        sample_id = nanostat_file.name.replace('.nanostat.txt', '')
        if not in_cohort(sample_id):
            continue
        if sample_id not in summary['samples']:
            summary['samples'][sample_id] = {}
        summary['samples'][sample_id]['nanostat'] = parse_nanostat(nanostat_file)

    for flagstat_file in sorted(results.glob("03_coverage/flagstat/*.flagstat.txt")):
        sample_id = flagstat_file.name.replace('.flagstat.txt', '')
        if not in_cohort(sample_id):
            continue
        if sample_id not in summary['samples']:
            summary['samples'][sample_id] = {}
        summary['samples'][sample_id]['flagstat'] = parse_flagstat(flagstat_file)

    for mosdepth_file in sorted(results.glob("03_coverage/*.mosdepth.summary.txt")):
        sample_id = mosdepth_file.name.replace('.mosdepth.summary.txt', '')
        if not in_cohort(sample_id):
            continue
        if sample_id not in summary['samples']:
            summary['samples'][sample_id] = {}
        summary['samples'][sample_id]['coverage'] = parse_mosdepth_summary(mosdepth_file)

    # Per-caller VCF stats
    for caller in ['gatk', 'bcftools', 'freebayes', 'deepvariant']:
        if caller == 'bcftools':
            # bcftools stays genome-wide by design (population genetics needs it);
            # GATK/FreeBayes/DeepVariant are panel-restricted at calling time. Use
            # bcftools' own panel-filtered VCF here so the cross-caller comparison
            # is apples-to-apples instead of ~40K vs ~15M records (see
            # compute_panel_bcftools_stats docstring).
            panel_vcf = results / "04_variants/bcftools/cardio/cohort.bcftools.cardio_extended.vcf.gz"
            if panel_vcf.exists():
                summary['callers'][caller] = compute_panel_bcftools_stats(panel_vcf)
                continue
        stats_files = list(results.glob(f"04_variants/{caller}/stats/*.bcftools.stats.txt"))
        if stats_files:
            summary['callers'][caller] = parse_bcftools_stats(stats_files[0])

    # Cohort-level summary
    n_samples = len(summary['samples'])
    if n_samples > 0:
        coverages = [
            s.get('coverage', {}).get('mean_coverage', 0)
            for s in summary['samples'].values()
        ]
        mapping_rates = [
            s.get('flagstat', {}).get('mapping_rate_pct', 0)
            for s in summary['samples'].values()
        ]
        coverages = [c for c in coverages if c > 0]
        mapping_rates = [r for r in mapping_rates if r > 0]

        summary['cohort'] = {
            'n_samples': n_samples,
            'mean_coverage': round(sum(coverages) / len(coverages), 1) if coverages else 0,
            'min_coverage':  round(min(coverages), 1) if coverages else 0,
            'max_coverage':  round(max(coverages), 1) if coverages else 0,
            'mean_mapping_rate': round(sum(mapping_rates) / len(mapping_rates), 2) if mapping_rates else 0,
            'low_coverage_samples': [
                sid for sid, s in summary['samples'].items()
                if s.get('coverage', {}).get('mean_coverage', 99) < 10
            ],
        }

    return summary


def main(results_dir, output_json, samplesheet_path=None):
    print(f"Collecting QC stats from: {results_dir}")
    stats = collect_all_stats(results_dir, samplesheet_path)

    out_path = Path(output_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(stats, f, indent=2)

    print(f"QC summary saved: {out_path}")
    print(f"Samples processed: {stats['cohort'].get('n_samples', 0)}")
    print(f"Mean coverage: {stats['cohort'].get('mean_coverage', 'N/A')}x")
    if stats['cohort'].get('low_coverage_samples'):
        print(f"WARNING: Low coverage samples: {stats['cohort']['low_coverage_samples']}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--results",  default="results")
    parser.add_argument("--output",   default="results/qc_summary.json")
    parser.add_argument("--samplesheet", default=None,
                         help="CSV with a sample_id column — restricts cohort stats to these samples only")
    args = parser.parse_args()
    main(args.results, args.output, args.samplesheet)
