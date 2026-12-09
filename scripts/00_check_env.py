#!/usr/bin/env python3
"""
00_check_env.py — Pre-flight environment validation for IJN pipeline.
Reads all paths from the config file; never writes or overwrites any file.

Usage:
    python3 00_check_env.py --config /path/to/config.yml
"""
import sys
import os
import subprocess
import argparse
from pathlib import Path

try:
    import yaml
except ImportError:
    print("ERROR: pyyaml not installed. Run: conda run -n cardio pip install pyyaml")
    sys.exit(1)

PLATFORM_TOOLS = {
    "pacbio":   ["pbmm2", "pbsv", "sniffles", "NanoStat"],
    "illumina": ["bwa-mem2", "fastp", "sniffles"],
    "ont":      ["minimap2", "run_clair3.sh", "sniffles", "NanoStat"],
}

COMMON_TOOLS = ["samtools", "bcftools", "freebayes", "gatk", "mosdepth",
                "fastqc", "multiqc", "miniwdl"]

SEP = "─" * 62


def run(cmd, timeout=30):
    try:
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
        return r.returncode == 0, (r.stdout.strip() or r.stderr.strip())
    except subprocess.TimeoutExpired:
        return False, "timeout"
    except Exception as e:
        return False, str(e)


def tool_version(tool):
    """Get version string for a tool from the cardio conda env."""
    ok, out = run(f"conda run -n cardio {tool} --version 2>&1 | head -1", timeout=60)
    if not ok and tool == "gatk":
        ok, out = run(f"conda run -n cardio gatk --version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1", timeout=90)
    ver = ""
    for tok in (out or "").split():
        if tok[0].isdigit() and "." in tok:
            ver = tok.strip("(),")
            break
    return ver or "found"


def check_tool_in_cardio(tool):
    ok, _ = run(f"conda run -n cardio which {tool} 2>/dev/null", timeout=30)
    return ok


def load_config(config_path):
    with open(config_path) as f:
        return yaml.safe_load(f)


def check_tools(platform):
    print(f"\n{SEP}")
    print("TOOLS — cardio conda environment")
    print(SEP)
    all_ok = True
    tools = COMMON_TOOLS + PLATFORM_TOOLS.get(platform, [])
    for tool in tools:
        if check_tool_in_cardio(tool):
            ver = tool_version(tool)
            print(f"  ✓  {tool:<22} {ver}")
        else:
            print(f"  ✗  {tool:<22} NOT FOUND in cardio env")
            if tool not in ("run_clair3.sh", "miniwdl"):
                all_ok = False
    # Nextflow in nf env
    ok, _ = run("conda run -n nf which nextflow 2>/dev/null", timeout=20)
    if ok:
        _, nfver = run("conda run -n nf nextflow -version 2>&1 | grep -oE '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1")
        print(f"  ✓  {'nextflow':<22} {nfver.strip() or 'found'}  (nf env)")
    else:
        print(f"  ✗  {'nextflow':<22} NOT FOUND in nf env")
        all_ok = False
    return all_ok


def check_files(cfg):
    print(f"\n{SEP}")
    print("REFERENCE & ANNOTATION FILES")
    print(SEP)
    all_ok = True
    checks = [
        ("ref",         "Reference FASTA"),
        ("ref_fai",     "FASTA index (.fai)"),
        ("ref_dict",    "Sequence dictionary (.dict)"),
    ]
    for key, label in checks:
        path = cfg.get(key)
        if not path:
            print(f"  ~  {label:<40} (not set)")
            continue
        p = Path(path)
        if p.exists():
            size_gb = p.stat().st_size / 1e9
            size_str = f"  {size_gb:.1f} GB" if size_gb >= 0.1 else ""
            print(f"  ✓  {label:<40} {p.name}{size_str}")
        else:
            print(f"  ✗  {label:<40} NOT FOUND: {path}")
            all_ok = False

    # pbmm2 .mmi index (optional but speeds up alignment)
    mmi = cfg.get("ref_mmi")
    if mmi:
        p = Path(mmi)
        if p.exists() and p.stat().st_size > 0:
            size_gb = p.stat().st_size / 1e9
            print(f"  ✓  {'pbmm2 MMI index':<40} {p.name}  {size_gb:.1f} GB")
        else:
            print(f"  ~  {'pbmm2 MMI index':<40} not found — pbmm2 will auto-index (slower first run)")

    # snpEff
    jar = cfg.get("snpeff_jar", "tools/snpEff/snpEff.jar")
    db  = cfg.get("snpeff_db",  "GRCh38.99")
    if Path(jar).exists():
        print(f"  ✓  {'snpEff jar':<40} {jar}")
        db_path = Path(jar).parent / "data" / db
        if db_path.exists():
            print(f"  ✓  {'snpEff database':<40} {db}")
        else:
            print(f"  ~  {'snpEff database':<40} {db} not found — will auto-download")
    else:
        print(f"  ~  {'snpEff jar':<40} not found — annotation will be skipped")

    # GATK bundle (only needed for Illumina BQSR — skip check for PacBio/ONT)
    platform = cfg.get("platform", "pacbio")
    if platform == "illumina" and cfg.get("run_bqsr", False):
        for key in ("bqsr_dbsnp", "bqsr_mills", "bqsr_1000g"):
            path = cfg.get(key)
            label = key.replace("bqsr_", "GATK bundle: ")
            if path and Path(path).exists():
                print(f"  ✓  {label:<40}")
            elif path:
                print(f"  ✗  {label:<40} NOT FOUND: {path}")
                all_ok = False
            else:
                print(f"  ~  {label:<40} not set (BQSR will be skipped)")

    # Optional annotation/resource files — only validated if explicitly set,
    # since a set-but-missing path otherwise silently breaks the relevant
    # pipeline stage hours into a run instead of failing pre-flight in seconds
    # (e.g. tandem_repeats_bed pointing at a file that was never downloaded).
    optional_resources = [
        ("tandem_repeats_bed", "pbsv tandem-repeats BED"),
        ("clinvar_vcf",        "ClinVar VCF"),
        ("gnomad_genome_vcf",  "gnomAD genome VCF"),
        ("gnomad_exome_vcf",   "gnomAD exome VCF"),
        ("blacklist_bed",      "ENCODE blacklist BED"),
        ("gtf",                "GTF annotation"),
        ("gff",                "GFF3 annotation"),
        ("basic_gtf",          "Basic GTF annotation"),
        ("pbwdl_ref_map",      "pbWDL reference map TSV"),
    ]
    for key, label in optional_resources:
        path = cfg.get(key)
        if not path:
            print(f"  ~  {label:<40} (not set — feature skipped)")
            continue
        p = Path(path)
        if p.exists():
            print(f"  ✓  {label:<40} {p.name}")
        else:
            print(f"  ✗  {label:<40} SET BUT NOT FOUND: {path}")
            all_ok = False

    pbwdl_dir = cfg.get("pbwdl_dir")
    if pbwdl_dir:
        if Path(pbwdl_dir).is_dir():
            print(f"  ✓  {'pbWDL workflow dir':<40} {pbwdl_dir}")
        else:
            print(f"  ✗  {'pbWDL workflow dir':<40} SET BUT NOT FOUND: {pbwdl_dir}")
            all_ok = False

    return all_ok


def check_samples(cfg):
    print(f"\n{SEP}")
    print("INPUT SAMPLES")
    print(SEP)

    samplesheet = cfg.get("samplesheet")
    input_dir   = cfg.get("input_dir")

    if samplesheet and samplesheet != "null":
        p = Path(samplesheet)
        if not p.exists():
            print(f"  ✗  Samplesheet not found: {samplesheet}")
            return False
        with open(p) as f:
            lines = [l.strip() for l in f if l.strip() and not l.startswith("sample_id")]
        n = len(lines)
        print(f"  ✓  Samplesheet: {p.name}  ({n} samples)")
        missing = 0
        for i, line in enumerate(lines):
            parts = line.split(",")
            if len(parts) < 2:
                continue
            sid, bam = parts[0], parts[1]
            bp = Path(bam)
            if not bp.exists():
                print(f"  ✗  {sid}: file not found: {bam}")
                missing += 1
            elif i < 5:
                size_gb = bp.stat().st_size / 1e9
                print(f"  ✓  {sid:<15} {bp.name}  ({size_gb:.0f} GB)")
        if n > 5:
            shown = min(5, n - missing)
            print(f"       ... and {n - shown} more")
        if missing:
            print(f"  ✗  {missing} BAM file(s) missing")
            return False
        return True

    elif input_dir and input_dir != "null":
        d = Path(input_dir)
        if not d.exists():
            print(f"  ✗  input_dir not found: {input_dir}")
            return False
        bams = list(d.rglob("*.bam")) + list(d.rglob("*.ccs.bam")) + \
               list(d.rglob("*.fastq.gz")) + list(d.rglob("*.fq.gz"))
        bams = list(set(bams))
        print(f"  ✓  input_dir: {input_dir}  ({len(bams)} BAM/FASTQ files found)")
        return len(bams) > 0

    else:
        print("  ✗  Neither samplesheet nor input_dir set in config")
        return False


def check_output(cfg):
    print(f"\n{SEP}")
    print("OUTPUT DIRECTORY")
    print(SEP)
    outdir = cfg.get("outdir", "results")
    p = Path(outdir)
    p.mkdir(parents=True, exist_ok=True)
    print(f"  ✓  {outdir}")

    # Disk space
    print(f"\n{SEP}")
    print("DISK SPACE")
    print(SEP)
    for path in [outdir, str(Path(cfg.get("input_dir") or "data")), "/tmp"]:
        root = path
        while root and not Path(root).exists():
            root = str(Path(root).parent)
        ok, out = run(f"df -h '{root}' 2>/dev/null | tail -1")
        if ok and out:
            parts = out.split()
            if len(parts) >= 5:
                avail, pct = parts[3], parts[4]
                flag = "  ⚠" if int(pct.strip("%")) > 95 else "  ✓"
                print(f"{flag}  {path:<45} {avail} available  ({pct} used)")


def check_docker(cfg):
    platform = cfg.get("platform", "pacbio")
    run_dv = cfg.get("run_deepvariant", False)
    run_manta = cfg.get("run_manta", False)
    if not run_dv and not run_manta:
        return
    print(f"\n{SEP}")
    print("DOCKER (DeepVariant / Manta)")
    print(SEP)
    ok, _ = run("docker info 2>/dev/null", timeout=10)
    if ok:
        print("  ✓  Docker daemon running")
        if run_dv:
            ok2, _ = run("docker images 2>/dev/null | grep deepvariant")
            print(f"  {'✓' if ok2 else '~'}  DeepVariant image {'present' if ok2 else 'not pulled — run: docker pull google/deepvariant:1.6.1'}")
        if run_manta:
            ok3, _ = run("docker images 2>/dev/null | grep manta")
            print(f"  {'✓' if ok3 else '~'}  Manta image {'present' if ok3 else 'not pulled — run: docker pull szarate/manta:latest'}")
    else:
        print("  ~  Docker not running — DeepVariant/Manta will be skipped")


def main():
    parser = argparse.ArgumentParser(description="IJN pipeline pre-flight check")
    parser.add_argument("--config", required=True, help="Path to config.yml")
    args = parser.parse_args()

    cfg_path = Path(args.config)
    if not cfg_path.exists():
        print(f"ERROR: Config not found: {cfg_path}")
        sys.exit(1)

    cfg = load_config(cfg_path)
    platform = cfg.get("platform", "pacbio")

    print("=" * 62)
    print(f"  IJN Cardiomyopathy Pipeline — Pre-flight Check")
    print(f"  Config  : {cfg_path}")
    print(f"  Platform: {platform}")
    print(f"  Project : {cfg.get('project_id', '-')}")
    print("=" * 62)

    tools_ok   = check_tools(platform)
    files_ok   = check_files(cfg)
    samples_ok = check_samples(cfg)
    check_output(cfg)
    check_docker(cfg)

    print(f"\n{'=' * 62}")
    if tools_ok and files_ok and samples_ok:
        print("  ✓  All checks passed — pipeline is ready to run")
        print("=" * 62)
        print(f"""
  Run the pipeline:
    bash {Path(args.config).resolve().parent}/run_pipeline.sh \\
        --config {args.config}

  Resume a failed run:
    bash {Path(args.config).resolve().parent}/run_pipeline.sh \\
        --config {args.config} --resume
        """)
        sys.exit(0)
    else:
        print("  ✗  Some checks failed — review above before running")
        print("=" * 62)
        sys.exit(1)


if __name__ == "__main__":
    main()
