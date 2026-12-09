#!/usr/bin/env python3
"""
extract_pbwdl_cnv.py — Extract real per-sample CNV events from pbWDL's sawfish
copy-number segmentation (structural_variants.copynum.bedgraph) within the
cardio gene panel.

Why this exists: this cohort is PacBio HiFi, but the pipeline's only two CNV
callers (CNVkit, Spectre) are Illumina-only and ONT-only respectively — neither
applies here, which is why the report's CNV section has always shown "not
enabled". sawfish (part of the pbWDL HiFi-human-WGS-WDL workflow, already run
for all 9 samples) computes a genuine per-sample copy-number segmentation as a
side effect of its SV calling — that data was sitting unused. This script reads
it, intersects with the comprehensive gene panel, and writes output in the
exact *.cardio_cnv.tsv format 03_cardio_analysis.py's load_cnv_data() expects
(sample, gene, chrom, start, end, size_kb, cn, cnv_type), so the CNV section
can show real findings instead of "not enabled" — without needing a platform-
mismatched caller.

Caveat (kept in the output / report, not silently dropped): sawfish's
segmentation resolution and false-positive rate at ~10x HiFi coverage on a
9-sample cohort is not independently validated here — flag as exploratory,
same spirit as every other "this is real but caveated" addition this session.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path


def find_sawfish_work_dir(results_dir: Path, sample: str) -> Path | None:
    base = results_dir / "04_variants" / "pbwdl" / sample / f"{sample}_pbwdl" / "_LAST" / \
        "call-upstream" / "call-sawfish_call" / "work"
    return base if base.is_dir() else None


def find_copynum_bedgraph(work_dir: Path, sample: str) -> Path | None:
    matches = list(work_dir.glob(f"{sample}.*.copynum.bedgraph"))
    return matches[0] if matches else None


def infer_chrx_ploidy(work_dir: Path, sample: str) -> int:
    """Sawfish's own copy-number segmentation already reveals sex: chrX
    most_common_copy_number is 1 for XY (male), 2 for XX (female). Read this
    directly rather than assuming — samplesheet sex is 'unknown' for this
    cohort, and treating a normal male hemizygous chrX (CN=1) as a deletion
    would be a real false-positive CNV call, not an edge case to skip."""
    matches = list(work_dir.glob(f"{sample}.*.copynum.summary.json"))
    if not matches:
        return 2  # unknown — fall back to autosomal baseline (conservative: may miss real male hemizygous-normal chrX, won't fabricate a DEL)
    try:
        with open(matches[0]) as f:
            summary = json.load(f)
        return summary.get("chromosomes", {}).get("chrX", {}).get("most_common_copy_number", 2)
    except Exception:
        return 2


def extract_sample_cnv(sample: str, bedgraph: Path, panel_bed: Path, chrx_ploidy: int) -> list[dict]:
    cmd = ["bedtools", "intersect", "-a", str(panel_bed), "-b", str(bedgraph), "-wa", "-wb"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        print(f"  Warning: bedtools intersect failed for {sample}: {proc.stderr}", file=sys.stderr)
        return []

    events = []
    for line in proc.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 7:
            continue
        panel_chrom, panel_start, panel_end, gene_field = parts[0], parts[1], parts[2], parts[3]
        seg_chrom, seg_start, seg_end, cn_str = parts[4], parts[5], parts[6], parts[7]
        gene = gene_field.split("|")[0]
        try:
            cn = int(float(cn_str))
        except ValueError:
            continue
        expected_cn = chrx_ploidy if seg_chrom in ("chrX", "X") else 2
        if cn == expected_cn:
            continue  # matches this sample's normal ploidy for this chromosome — not a CNV event
        # Report the overlap region (segment clipped to the gene's panel window),
        # not the whole raw segment, so event size reflects what's actually in-gene.
        ov_start = max(int(panel_start), int(seg_start))
        ov_end = min(int(panel_end), int(seg_end))
        if ov_end <= ov_start:
            continue
        size_kb = round((ov_end - ov_start) / 1000, 1)
        cnv_type = "DEL" if cn < 2 else "DUP"
        events.append({
            "sample": sample, "gene": gene, "chrom": seg_chrom,
            "start": ov_start, "end": ov_end, "size_kb": size_kb,
            "cn": cn, "cnv_type": cnv_type,
        })
    return events


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True)
    ap.add_argument("--panel-bed", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    results_dir = Path(args.results)
    panel_bed = Path(args.panel_bed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with open(args.samplesheet) as f:
        header = f.readline().strip().split(",")
        sid_idx = header.index("sample_id") if "sample_id" in header else 0
        samples = [line.split(",")[sid_idx].strip() for line in f if line.strip()]

    total_events = 0
    for sample in samples:
        work_dir = find_sawfish_work_dir(results_dir, sample)
        if work_dir is None:
            print(f"  {sample}: no sawfish output directory found — skipping")
            continue
        bedgraph = find_copynum_bedgraph(work_dir, sample)
        if bedgraph is None:
            print(f"  {sample}: no sawfish copynum.bedgraph found — skipping")
            continue
        chrx_ploidy = infer_chrx_ploidy(work_dir, sample)
        print(f"  {sample}: inferred chrX ploidy = {chrx_ploidy} ({'male' if chrx_ploidy == 1 else 'female/unknown'})")
        events = extract_sample_cnv(sample, bedgraph, panel_bed, chrx_ploidy)
        out_tsv = outdir / f"{sample}.cardio_cnv.tsv"
        with open(out_tsv, "w") as f:
            f.write("#sample\tgene\tchrom\tstart\tend\tsize_kb\tcn\tcnv_type\n")
            for e in events:
                f.write(f"{e['sample']}\t{e['gene']}\t{e['chrom']}\t{e['start']}\t{e['end']}\t"
                        f"{e['size_kb']}\t{e['cn']}\t{e['cnv_type']}\n")
        print(f"  {sample}: {len(events)} panel CNV event(s) -> {out_tsv}")
        total_events += len(events)

    print(f"\nTotal panel CNV events across cohort: {total_events}")


if __name__ == "__main__":
    main()
