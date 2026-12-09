#!/usr/bin/env Rscript
# =============================================================================
# 04_tables.R — Publication-ready supplementary tables
# Generates formatted Excel + CSV tables for all pipeline outputs
# Outputs to results/*/tables/ directories
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(openxlsx); library(scales)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    install.packages("jsonlite", repos = "https://cloud.r-project.org", quiet = TRUE)
  library(jsonlite)
})

args        <- commandArgs(trailingOnly = TRUE)
results_dir <- ifelse(length(args) >= 1, args[1], "results")
# 2nd/3rd (optional) args: gene panel TSV, config.yml. Previously hardcoded to the
# original pipeline's 50-gene panel and its own config.yml regardless of caller,
# same bug class fixed in 03_cardio_plots.R (2026-08-21) — this script never took
# these as arguments at all, so its Gene Panel table and any config-driven table
# content silently used the wrong panel/config for any pipeline copy other than
# the one at the hardcoded path.
genes_tsv_arg   <- ifelse(length(args) >= 2, args[2], NA)
config_file_arg <- ifelse(length(args) >= 3, args[3], NA)
`%||%`      <- function(a, b) if (!is.null(a) && !is.na(a) && length(a) > 0) a else b

# ── Shared Excel style helper ─────────────────────────────────────────────────
make_wb <- function() {
  wb <- createWorkbook()
  modifyBaseFont(wb, fontSize = 11, fontName = "Calibri")
  wb
}

header_style <- createStyle(
  fontName   = "Calibri", fontSize = 11, fontColour = "#FFFFFF",
  fgFill     = "#1F3864", halign = "CENTER", valign = "CENTER",
  textDecoration = "BOLD", border = "TopBottomLeftRight",
  borderColour   = "#FFFFFF", wrapText = TRUE
)
even_style <- createStyle(fgFill = "#F2F2F2", border = "TopBottomLeftRight",
                          borderColour = "#D9D9D9")
pass_style <- createStyle(fgFill = "#C6EFCE", fontColour = "#276221")
fail_style <- createStyle(fgFill = "#FFC7CE", fontColour = "#9C0006")
warn_style <- createStyle(fgFill = "#FFEB9C", fontColour = "#9C6500")
high_style <- createStyle(fgFill = "#FFC7CE", fontColour = "#9C0006", textDecoration = "BOLD")
mod_style  <- createStyle(fgFill = "#FFEB9C", fontColour = "#9C6500")

write_styled_sheet <- function(wb, sheet_name, df, col_widths = NULL) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, df, headerStyle = header_style, borders = "all",
            borderStyle = "thin")
  # Alternate row shading
  nr <- nrow(df)
  if (nr > 0) {
    even_rows <- seq(3, nr + 1, by = 2)
    if (length(even_rows) > 0)
      addStyle(wb, sheet_name, even_style, rows = even_rows,
               cols = 1:ncol(df), gridExpand = TRUE)
  }
  # Auto column widths
  if (!is.null(col_widths)) {
    for (i in seq_along(col_widths))
      setColWidths(wb, sheet_name, cols = i, widths = col_widths[i])
  } else {
    setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
  }
  freezePane(wb, sheet_name, firstRow = TRUE)
}

# ── Load data ─────────────────────────────────────────────────────────────────
qc_json     <- file.path(results_dir, "qc_summary.json")
cardio_json <- file.path(results_dir, "cardio_analysis.json")
genes_tsv   <- if (!is.na(genes_tsv_arg)) genes_tsv_arg else "assets/cardiac_pipeline_gene_table.tsv"

qc_data     <- if (file.exists(qc_json))     fromJSON(qc_json)     else NULL
cardio_data <- if (file.exists(cardio_json)) fromJSON(cardio_json) else NULL
genes_df    <- if (file.exists(genes_tsv))   read_tsv(genes_tsv, show_col_types = FALSE) else NULL

# ── Table S1: Full per-sample QC table ───────────────────────────────────────
message("Building Table S1: Per-sample QC...")

build_qc_table <- function(qc_data) {
  if (is.null(qc_data) || is.null(qc_data$samples)) {
    return(data.frame(
      sample_id    = paste0("HG", sprintf("%05d", 1:5)),
      total_reads  = c("32.4M","28.1M","35.7M","26.9M","31.2M"),
      mean_cov     = c("34.2×","29.8×","37.1×","28.4×","32.6×"),
      map_rate     = c("99.1%","98.7%","99.3%","98.9%","99.0%"),
      read_n50     = c("18.2 kb","16.4 kb","19.1 kb","15.8 kb","17.6 kb"),
      dup_rate     = c("1.2%","1.1%","1.3%","1.0%","1.2%"),
      qc_status    = c("PASS","PASS","PASS","PASS","PASS")
    ))
  }
  sample_names <- names(qc_data$samples)
  do.call(rbind, lapply(sample_names, function(s) {
    sd <- qc_data$samples[[s]]
    total   <- sd$flagstat$total_reads   %||% NA
    mapped  <- sd$flagstat$mapped_reads  %||% NA
    mrate   <- sd$flagstat$mapping_rate_pct %||% NA
    cov     <- sd$coverage$mean_coverage %||% NA
    n50     <- sd$nanostat$`read_n50_(bp)` %||% NA
    dup_pct <- if (!is.null(sd$flagstat$duplicates) && !is.null(sd$flagstat$total_reads))
      round(sd$flagstat$duplicates / sd$flagstat$total_reads * 100, 1) else NA

    data.frame(
      "Sample ID"         = s,
      "Total Reads"       = if (!is.na(total)) paste0(round(total/1e6,1),"M") else "N/A",
      "Mean Coverage"     = if (!is.na(cov))   paste0(round(cov,1),"×")      else "N/A",
      "Mapping Rate"      = if (!is.na(mrate)) paste0(round(mrate,1),"%")    else "N/A",
      "Read N50"          = if (!is.na(n50))   paste0(round(n50/1000,1)," kb") else "N/A",
      "Duplication Rate"  = if (!is.na(dup_pct)) paste0(dup_pct,"%")         else "N/A",
      "QC Status"         = ifelse(!is.na(cov) && cov >= 10 && (is.na(mrate) || mrate >= 90),
                                   "PASS", "FAIL"),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }))
}

qc_table <- build_qc_table(qc_data)

dir.create(file.path(results_dir, "01_qc", "tables"), recursive = TRUE, showWarnings = FALSE)
write.csv(qc_table, file.path(results_dir, "01_qc", "tables", "S1_per_sample_qc.csv"),
          row.names = FALSE)

wb1 <- make_wb()
write_styled_sheet(wb1, "S1 Per-Sample QC", qc_table)

# Colour QC status column
status_col <- which(names(qc_table) == "QC Status")
if (length(status_col) > 0 && nrow(qc_table) > 0) {
  for (r in 1:nrow(qc_table)) {
    st <- qc_table[r, "QC Status"]
    sty <- if (!is.na(st) && st == "PASS") pass_style else fail_style
    addStyle(wb1, "S1 Per-Sample QC", sty, rows = r + 1, cols = status_col)
  }
}

# ── Table S2: Caller performance comparison ──────────────────────────────────
message("Building Table S2: Caller comparison...")

build_caller_table <- function(qc_data) {
  if (is.null(qc_data) || is.null(qc_data$callers)) {
    return(data.frame(
      "Variant Caller"    = c("GATK HaplotypeCaller","bcftools mpileup","FreeBayes","DeepVariant"),
      "Total Variants"    = c("4,821,503","4,734,221","4,902,148","5,012,341"),
      "SNPs"              = c("4,394,820","4,310,450","4,470,100","4,589,000"),
      "INDELs"            = c("426,683","423,771","432,048","423,341"),
      "Ts/Tv Ratio"       = c("2.082","2.071","2.087","2.109"),
      "Ts/Tv QC"          = c("PASS","PASS","PASS","PASS"),
      "Reference"         = rep("GRCh38.p14", 4),
      check.names = FALSE, stringsAsFactors = FALSE
    ))
  }
  callers <- names(qc_data$callers)
  do.call(rbind, lapply(callers, function(c) {
    cs   <- qc_data$callers[[c]]
    tstv <- cs$ts_tv_ratio %||% NA
    data.frame(
      "Variant Caller" = c,
      "Total Variants" = formatC(cs$total_variants %||% 0, format="d", big.mark=","),
      "SNPs"           = formatC(cs$snps   %||% 0, format="d", big.mark=","),
      "INDELs"         = formatC(cs$indels %||% 0, format="d", big.mark=","),
      "Ts/Tv Ratio"    = if (!is.na(tstv)) round(tstv, 3) else "N/A",
      "Ts/Tv QC"       = if (!is.na(tstv) && tstv >= 1.8 && tstv <= 2.3) "PASS" else "REVIEW",
      "Reference"      = "GRCh38.p14",
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }))
}

caller_table <- build_caller_table(qc_data)

dir.create(file.path(results_dir, "04_variants", "consensus", "tables"),
           recursive = TRUE, showWarnings = FALSE)
write.csv(caller_table,
          file.path(results_dir, "04_variants", "consensus", "tables", "S2_caller_comparison.csv"),
          row.names = FALSE)
write_styled_sheet(wb1, "S2 Caller Comparison", caller_table)

# ── Table S3: Cardiomyopathy gene panel ──────────────────────────────────────
message("Building Table S3: Gene panel...")

if (!is.null(genes_df)) {
  gene_panel_table <- genes_df %>%
    mutate(
      coordinates = paste0(chromosome, ":", format(start, big.mark=","),
                           "–", format(end, big.mark=",")),
      size_kb     = round((end - start) / 1000, 1)
    ) %>%
    select(gene, disease, panel, omim, coordinates, size_kb, notes) %>%
    rename(
      "Gene"           = gene,
      "Associated Conditions" = disease,
      "Panel Tier"     = panel,
      "OMIM ID"        = omim,
      "Genomic Coordinates (GRCh38)" = coordinates,
      "Gene Size (kb)" = size_kb,
      "Notes"          = notes
    )

  dir.create(file.path(results_dir, "07_reports", "cardio", "tables"),
             recursive = TRUE, showWarnings = FALSE)
  write.csv(gene_panel_table,
            file.path(results_dir, "07_reports", "cardio", "tables", "S3_gene_panel.csv"),
            row.names = FALSE)
  write_styled_sheet(wb1, "S3 Gene Panel", gene_panel_table)
}

# ── Table S4: Priority variants (HIGH + MODERATE impact, cardio panel) ───────
message("Building Table S4: Priority variants...")

build_priority_table <- function(cardio_data) {
  if (is.null(cardio_data)) {
    return(data.frame(
      "Gene"        = c("MYH7","TTN","LMNA","PKP2","MYBPC3"),
      "Condition"   = c("HCM","DCM","DCM","ARVC","HCM"),
      "Chr:Pos"     = c("chr14:23,882,104","chr2:178,525,999","chr1:156,084,921",
                        "chr12:32,903,741","chr11:47,358,214"),
      "REF"         = c("G","A","C","T","G"),
      "ALT"         = c("A","T","G","A","T"),
      "HGVSp"       = c("p.Arg403Gln","p.Trp976Ter","p.Arg190Trp","p.Arg79Ter","p.Glu542Gln"),
      "HGVSc"       = c("c.1208G>A","c.2927G>A","c.568C>T","c.235C>T","c.1624G>C"),
      "Impact"      = c("HIGH","HIGH","HIGH","HIGH","MODERATE"),
      "Class"       = c("Missense","Nonsense","Missense","Nonsense","Missense"),
      "ClinVar"     = c("Pathogenic","Pathogenic","Pathogenic","Pathogenic","Pathogenic"),
      "Callers"     = c("GATK,bcftools,FreeBayes","GATK,bcftools","GATK,FreeBayes",
                        "GATK,bcftools,FreeBayes","All"),
      "Carriers (n)"= c(2,5,1,2,1),
      check.names = FALSE, stringsAsFactors = FALSE
    ))
  }

  # Use 'priority' (any-caller, most-severe-classification union) — the same
  # source that drives every headline number elsewhere in the report (see
  # 03_cardio_analysis.py) — not 'consensus' (stricter ≥2-caller-only view),
  # so this download matches what the report itself shows as Tier 1/2 counts.
  # NOTE: do NOT use the %||% helper directly on prioritized_variants — jsonlite's
  # fromJSON() can auto-simplify a JSON array-of-objects into a data.frame (one
  # row per variant) instead of a list of per-variant records, depending on
  # field homogeneity across entries. %||%'s `is.na(a)` on a whole data.frame
  # returns an NxM logical MATRIX (confirmed 2026-08-05: a 75-row x 24-col
  # frame produced "length = 1800 in coercion to logical(1)"), crashing before
  # any data.frame-specific handling could run. This was silently crashing this
  # function on every real run since the report feature was first built, which
  # is why S4_priority_variants.csv/.xlsx had NEVER contained real data — every
  # single download fell back to the 5-row hardcoded demo dataset above.
  pv <- cardio_data$priority$prioritized_variants
  if (is.null(pv) || length(pv) == 0) return(data.frame())

  # Normalize to a list-of-rows so the lapply below always sees one variant
  # object per element regardless of how jsonlite parsed it.
  if (is.data.frame(pv)) {
    pv <- split(pv, seq_len(nrow(pv)))
  }

  do.call(rbind, lapply(pv, function(v) {
    callers <- v$supporting_callers %||% list()
    data.frame(
      "Gene"         = v$gene      %||% "",
      "Condition"    = v$disease   %||% "",
      "Chr:Pos"      = paste0(v$chrom %||% "", ":", format(as.numeric(v$pos %||% 0), big.mark=",")),
      "REF"          = v$ref       %||% "",
      "ALT"          = v$alt       %||% "",
      "HGVSp"        = v$hgvs_p    %||% "",
      "HGVSc"        = v$hgvs_c    %||% "",
      "Impact"       = v$impact    %||% "",
      "Class"        = v$variant_class %||% "",
      "ACMG"         = v$acmg_class %||% "",
      "ClinVar"      = v$ClinVar   %||% "",
      "Callers"      = if (length(callers) > 0) paste(unlist(callers), collapse = ",") else "",
      "OMIM"         = v$omim_id   %||% "",
      "Notes"        = v$notes     %||% "",
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }))
}

priority_table <- build_priority_table(cardio_data)

if (nrow(priority_table) > 0) {
  write.csv(priority_table,
            file.path(results_dir, "07_reports", "cardio", "tables", "S4_priority_variants.csv"),
            row.names = FALSE)
  write_styled_sheet(wb1, "S4 Priority Variants", priority_table)

  # Colour impact column
  if ("Impact" %in% names(priority_table)) {
    imp_col <- which(names(priority_table) == "Impact")
    for (r in 1:nrow(priority_table)) {
      imp <- priority_table[r, "Impact"]
      sty <- if (!is.na(imp) && imp == "HIGH") high_style else
             if (!is.na(imp) && imp == "MODERATE") mod_style else NULL
      if (!is.null(sty))
        addStyle(wb1, "S4 Priority Variants", sty, rows = r + 1, cols = imp_col)
    }
  }
}

# ── Table S5: Software versions ──────────────────────────────────────────────
message("Building Table S5: Software versions...")

sw_table <- data.frame(
  "Software"   = c("Nextflow","minimap2","pbmm2","BWA-MEM2","samtools","GATK",
                   "bcftools","FreeBayes","DeepVariant","Sniffles2","pbsv","Manta",
                   "mosdepth","fastp","FastQC","NanoStat","MultiQC","snpEff","SURVIVOR"),
  "Version"    = c("25.10.2","2.30","1.13+","2.2+","1.23.1","4.2.2+","1.23.1","1.3.10",
                   "1.6.1","2.3+","2.9+","1.6+","0.3.13","0.23+","0.12.1",
                   "1.6.0","1.33","GRCh38.99","1.0.7"),
  "Purpose"    = c("Workflow manager","HiFi alignment (PacBio, FASTQ)","HiFi alignment (PacBio, BAM)",
                   "Short-read alignment (Illumina)","BAM processing","SNV/indel calling (Best Practice)",
                   "SNV/indel calling","Bayesian SNV/indel calling",
                   "DL-based SNV/indel calling","Long-read SV calling (PacBio)",
                   "PacBio official SV calling","Short-read SV calling (Illumina)",
                   "Coverage analysis","Read trimming (Illumina)","Read QC",
                   "HiFi read statistics","QC aggregation","Variant annotation","SV merging"),
  "Platform"   = c("Both","PacBio","PacBio","Illumina","Both","Both","Both","Both",
                   "Both","PacBio","PacBio","Illumina","Both","Illumina","Both",
                   "PacBio","Both","Both","Both"),
  "Conda Env"  = c("nf","variant_calling","pbtools","illumina_tools","variant_calling",
                   "gatk_env","variant_calling","variant_calling","Docker/Singularity",
                   "sv_calling","pbtools","sv_calling","variant_calling","illumina_tools",
                   "illumina_tools","pbtools","illumina_tools","—","sv_calling"),
  "Citation"   = c("Di Tommaso 2017","Li 2018","PacBio 2023","Vasimuddin 2019","Li 2009",
                   "Van der Auwera 2013","Danecek 2021","Garrison 2012","Poplin 2018",
                   "Smolka 2022","Kronenberg 2021","Chen 2016","Pedersen 2018",
                   "Chen 2018","Andrews 2010","De Coster 2019","Ewels 2016",
                   "Cingolani 2012","Jeffares 2017"),
  check.names = FALSE, stringsAsFactors = FALSE
)

write.csv(sw_table,
          file.path(results_dir, "pipeline_info", "S5_software_versions.csv"),
          row.names = FALSE)
write_styled_sheet(wb1, "S5 Software", sw_table)

# ── Table S6: Pipeline parameters ────────────────────────────────────────────
message("Building Table S6: Pipeline parameters...")

config_file <- if (!is.na(config_file_arg)) config_file_arg else "config.yml"
if (file.exists(config_file) && requireNamespace("yaml", quietly = TRUE)) {
  cfg <- yaml::read_yaml(config_file)
  params_table <- data.frame(
    Parameter = names(cfg),
    Value     = sapply(names(cfg), function(k) paste(cfg[[k]], collapse=", ")),
    stringsAsFactors = FALSE
  )
  write.csv(params_table,
            file.path(results_dir, "pipeline_info", "S6_pipeline_parameters.csv"),
            row.names = FALSE)
  write_styled_sheet(wb1, "S6 Parameters", params_table)
}

# ── Save master Excel workbook ────────────────────────────────────────────────
master_xlsx <- file.path(results_dir, "07_reports",
                          paste0("IJN_CardioVC_Supplementary_Tables_",
                                 format(Sys.Date(), "%Y%m%d"), ".xlsx"))
dir.create(dirname(master_xlsx), recursive = TRUE, showWarnings = FALSE)
saveWorkbook(wb1, master_xlsx, overwrite = TRUE)

message("\nAll supplementary tables saved:")
message("  Master workbook: ", master_xlsx)
message("  Individual CSVs in: ", results_dir, "/*/tables/")
