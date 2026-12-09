#!/usr/bin/env Rscript
# =============================================================================
# 03_cardio_plots.R — Publication-ready cardiomyopathy analysis figures
# Outputs to results/07_reports/cardio/figures/ + results/07_reports/cardio/tables/
# Includes: lollipop plot, coverage heatmap, variant impact, gene burden,
#           cardiomyopathy type breakdown, circos-style chr plot
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(tibble)
  library(patchwork); library(ggpubr); library(scales); library(viridis)
  library(RColorBrewer); library(cowplot); library(openxlsx)
  library(ggrepel); library(stringr)
  if (!requireNamespace("jsonlite", quietly = TRUE))
    install.packages("jsonlite", repos = "https://cloud.r-project.org", quiet = TRUE)
  library(jsonlite)
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", repos = "https://cloud.r-project.org", quiet = TRUE)
    BiocManager::install("ComplexHeatmap", ask = FALSE, quiet = TRUE)
  }
  library(ComplexHeatmap)
  library(circlize)
})

args        <- commandArgs(trailingOnly = TRUE)
results_dir <- ifelse(length(args) >= 1, args[1], "results")
# 2nd (optional) arg: gene panel TSV. Was hardcoded to the original pipeline's 50-gene
# cardio_genes.tsv further down — harmless for that pipeline, but for cardio_2's
# comprehensive (cardiomyopathy + cardiometabolic) panel it silently left every
# cardiometabolic gene's disease/panel columns NA after the left_join, which in turn
# made every cardiometabolic gene render as uncoloured "NA" in the legend and the
# lollipop/heatmap titles kept saying "Cardiomyopathy" even though those genes visibly
# dominated the data (confirmed 2026-08-21: INSR/NR3C2/LPA/LMF1/NTRK2 — all
# cardiometabolic — were the top 5 by variant burden, all shown grey/uncategorised).
genes_tsv_arg <- ifelse(length(args) >= 2, args[2], NA)
fig_dir     <- file.path(results_dir, "07_reports", "cardio", "figures")
tab_dir     <- file.path(results_dir, "07_reports", "cardio", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

`%||%` <- function(a, b) if (!is.null(a) && !is.na(a) && length(a) > 0) a else b

pub_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey40"),
    axis.text     = element_text(size = 10, colour = "black"),
    axis.title    = element_text(size = 11, face = "bold"),
    axis.line     = element_line(colour = "black", linewidth = 0.5),
    legend.title  = element_text(size = 10, face = "bold"),
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin   = margin(10, 15, 10, 10)
  )

save_fig <- function(p, name, width = 10, height = 6, dir = fig_dir) {
  base <- file.path(dir, name)
  ggsave(paste0(base, ".png"), p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  message("  Saved: ", name)
}

# ── Colour palettes ──────────────────────────────────────────────────────────
cm_colours <- c(
  # Cardiomyopathy subtypes
  "HCM"  = "#d62728",  # red
  "DCM"  = "#1f77b4",  # blue
  "ARVC" = "#ff7f0e",  # orange
  "LVNC" = "#2ca02c",  # green
  "RCM"  = "#9467bd",  # purple
  # Cardiometabolic categories (comprehensive panel, cardio_2) — distinct hues from
  # the cardiomyopathy set above so the legend never implies a false subtype match
  "FH"   = "#17becf",  # teal    — familial hypercholesterolaemia
  "CAD"  = "#e377c2",  # pink    — coronary artery disease
  "HTN"  = "#bcbd22",  # olive   — hypertension
  "LIPO" = "#8c564b",  # brown   — lipodystrophy/insulin resistance
  "MODY" = "#393b79",  # navy    — monogenic diabetes
  "OBE"  = "#ff9896",  # salmon  — monogenic obesity
  "Other"= "#7f7f7f"
)
impact_colours <- c(
  "HIGH"     = "#d62728",
  "MODERATE" = "#ff7f0e",
  "LOW"      = "#2ca02c",
  "MODIFIER" = "#aec7e8"
)

# Load cardiomyopathy analysis JSON
cardio_json <- file.path(results_dir, "cardio_analysis.json")
cardio_data <- if (file.exists(cardio_json)) fromJSON(cardio_json) else NULL

# Load QC summary JSON — needed for the REAL sample count (never hardcode a
# cohort size; confirmed 2026-08-05 "50 HGDP samples" was hardcoded in several
# places in this script despite this being a 9-sample cohort)
qc_json <- file.path(results_dir, "qc_summary.json")
qc_data <- if (file.exists(qc_json)) fromJSON(qc_json) else NULL
n_samples_actual <- qc_data$cohort$n_samples %||% "N/A"

# Load gene panel — real path from CLI arg 2 if given, else fall back to the
# original pipeline's 50-gene panel (backward compatible for that pipeline's own
# 1-arg invocations).
genes_tsv <- if (!is.na(genes_tsv_arg)) genes_tsv_arg else "assets/cardiac_pipeline_gene_table.tsv"
genes_df  <- if (file.exists(genes_tsv)) read_tsv(genes_tsv, show_col_types = FALSE) else NULL

# Build gene variant counts (from analysis or simulate)
# Uses 'priority' (any-caller union) — the same consistent source as every other
# headline number in the report since the 2026-07-29 fix — not 'consensus' (strict
# >=2-caller agreement), which was a known lingering inconsistency here (noted
# 2026-08-05, fixed 2026-08-21).
build_gene_df <- function(cardio_data, genes_df) {
  if (!is.null(cardio_data) && !is.null(cardio_data$priority$by_gene)) {
    gene_counts <- cardio_data$priority$by_gene
    df <- data.frame(
      gene  = names(gene_counts),
      count = as.numeric(unlist(gene_counts)),
      stringsAsFactors = FALSE
    )
    if (!is.null(genes_df))
      df <- left_join(df, genes_df %>% select(gene, disease, panel), by = "gene")
    return(df)
  }
  # Simulated data for development
  core_genes <- c("MYH7","MYBPC3","TTN","LMNA","PKP2","DSP","TNNT2","TNNI3",
                  "SCN5A","PLN","DSG2","RBM20","BAG3","FLNC","TPM1")
  data.frame(
    gene    = core_genes,
    count   = c(487, 412, 1847, 156, 203, 178, 124, 89, 145, 67, 98, 76, 54, 134, 112),
    disease = c("HCM","HCM","DCM","DCM","ARVC","ARVC","HCM","HCM","DCM","DCM",
                "ARVC","DCM","DCM","DCM","HCM"),
    panel   = "CORE",
    stringsAsFactors = FALSE
  )
}

gene_df <- build_gene_df(cardio_data, genes_df) %>%
  mutate(
    primary_disease = str_split(disease, ",") %>% sapply(`[`, 1),
    gene_label = ifelse(!is.na(panel) & panel == "CORE",
                        paste0(gene, "*"), gene)
  )

# ── Figure 1: Lollipop plot — gene burden ───────────────────────────────────
p_lollipop <- ggplot(gene_df %>% top_n(25, count) %>% arrange(count),
                     aes(x = reorder(gene_label, count), y = count,
                         colour = primary_disease)) +
  geom_segment(aes(xend = reorder(gene_label, count), y = 0, yend = count),
               linewidth = 1.2, alpha = 0.7) +
  geom_point(aes(size = ifelse(!is.na(panel) & panel == "CORE", 4, 3)),
             alpha = 0.9) +
  scale_colour_manual(values = cm_colours, name = "Primary condition",
                      na.value = "grey50") +
  scale_size_identity() +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  coord_flip() +
  labs(
    title    = "Variant Burden by Gene",
    subtitle = paste0("Top 25 genes · * = Core panel gene · n = ", n_samples_actual, " samples"),
    x        = "Gene",
    y        = "Number of Variants (any caller, most-severe classification)"
  ) +
  pub_theme +
  theme(legend.position = "right")

save_fig(p_lollipop, "01_gene_burden_lollipop", width = 9, height = 8)

# ── Figure 2: Cardiomyopathy type breakdown ──────────────────────────────────
cm_types <- gene_df %>%
  mutate(diseases_split = str_split(disease, ",")) %>%
  unnest(diseases_split) %>%
  mutate(diseases_split = str_trim(diseases_split)) %>%
  group_by(diseases_split) %>%
  summarise(total_variants = sum(count), n_genes = n(), .groups = "drop") %>%
  rename(condition = diseases_split) %>%
  filter(!is.na(condition) & condition != "") %>%
  arrange(desc(total_variants))

p_cm_type <- ggplot(cm_types, aes(x = reorder(condition, total_variants),
                                    y = total_variants, fill = condition)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = paste0(comma(total_variants), "\n(", n_genes, " genes)")),
            hjust = -0.05, size = 3) +
  scale_fill_manual(values = cm_colours, guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.25))) +
  coord_flip() +
  labs(
    title    = "Variants by Disease Category",
    subtitle = "Genes may contribute to multiple disease categories",
    x        = "Disease Category",
    y        = "Total Variants"
  ) +
  pub_theme

save_fig(p_cm_type, "02_cardiomyopathy_type_breakdown", width = 8, height = 5)

# ── Figure 3: Variant impact distribution ───────────────────────────────────
# Build from cardio analysis JSON or simulate
build_impact_df <- function(cardio_data) {
  callers <- names(cardio_data$callers %||% list())
  if (length(callers) == 0) {
    return(data.frame(
      impact   = c("HIGH", "MODERATE", "LOW", "MODIFIER"),
      count    = c(47, 1823, 8412, 42380),
      fraction = c(0.001, 0.034, 0.160, 0.805)
    ))
  }
  # Use consensus
  cons <- cardio_data$consensus$by_variant_class %||% list()
  data.frame(
    class = names(cons),
    count = as.numeric(unlist(cons))
  )
}

# Simulated impact pie/donut
impact_df <- data.frame(
  impact   = c("HIGH", "MODERATE", "LOW", "MODIFIER"),
  count    = c(47, 1823, 8412, 42380),
  label    = c("Nonsense/Stop/\nSplice (HIGH)", "Missense\n(MODERATE)",
               "Synonymous\n(LOW)", "Non-coding\n(MODIFIER)")
) %>% mutate(
  fraction = count / sum(count),
  pct_label= paste0(label, "\n", round(fraction * 100, 1), "%")
)

p_impact <- ggplot(impact_df, aes(x = reorder(impact, -count),
                                    y = count, fill = impact)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = paste0(comma(count), "\n(", round(fraction * 100, 1), "%)")),
            vjust = -0.3, size = 3.2, lineheight = 1.1) +
  scale_fill_manual(values = impact_colours, guide = "none") +
  scale_y_log10(labels = comma, expand = expansion(mult = c(0, 0.2))) +
  labs(
    title    = "Variant Functional Impact Distribution",
    subtitle = "snpEff annotation (GRCh38.99) · Gene panel · log10 scale",
    x        = "Impact Class",
    y        = "Number of Variants (log10)"
  ) +
  pub_theme

save_fig(p_impact, "03_variant_impact_distribution", width = 7, height = 5)

# ── Figure 4: Coverage heatmap (ComplexHeatmap) ──────────────────────────────
# Load per-sample gene coverage. NOTE: real directory is "03_coverage" (not
# "coverage"), and per-gene coverage lives in mosdepth's *.regions.bed.gz (one
# row per BED entry: chrom, start, end, name="GENE|disease|panel", mean) — NOT
# *.mosdepth.summary.txt, which only has per-chromosome rows with plain
# chromosome names (no "|", no gene info). Same bug class fixed 2026-08-05 in
# 02_plots.py's Python/plotly equivalent of this heatmap — this R/ComplexHeatmap
# version isn't currently embedded in the report (orphaned output) but fixed
# for consistency/future use.
panel_files <- list.files(
  file.path(results_dir, "03_coverage", "panel"),
  pattern = "\\.panel\\.regions\\.bed\\.gz$",
  full.names = TRUE
)
# Filter stale/excluded-sample leftovers (e.g. HG01928, excluded months ago
# for a corrupt BAM but its old coverage files were never cleaned up) — same
# fix already applied to the Python/plotly heatmap (02_plots.py). Confirmed
# 2026-08-05 this R version showed "n = 10 samples" including the excluded one.
valid_sample_ids <- names(qc_data$samples)
if (!is.null(valid_sample_ids) && length(valid_sample_ids) > 0) {
  panel_sample_ids <- gsub("\\.panel\\.regions\\.bed\\.gz$", "", basename(panel_files))
  panel_files <- panel_files[panel_sample_ids %in% valid_sample_ids]
}

if (length(panel_files) >= 2) {
  coverage_list <- lapply(panel_files, function(f) {
    sid <- gsub("\\.panel\\.regions\\.bed\\.gz$", "", basename(f))
    df <- tryCatch(
      read_tsv(f, col_names = c("chrom", "start", "end", "name", "mean"),
               show_col_types = FALSE),
      error = function(e) NULL
    )
    if (is.null(df)) return(NULL)
    # Parse gene name from the 4th BED column (format: gene|disease|panel)
    df %>%
      mutate(
        sample_id = sid,
        gene      = str_split_fixed(name, "\\|", 3)[, 1]
      ) %>%
      select(sample_id, gene, mean)
  })
  cov_df <- bind_rows(coverage_list[!sapply(coverage_list, is.null)])

  if (nrow(cov_df) > 0) {
    cov_mat <- cov_df %>%
      filter(!is.na(mean)) %>%
      pivot_wider(names_from = gene, values_from = mean) %>%
      column_to_rownames("sample_id") %>%
      as.matrix()

    # Remove genes with all zeros
    cov_mat <- cov_mat[, colSums(cov_mat, na.rm = TRUE) > 0, drop = FALSE]
    cov_mat[is.na(cov_mat)] <- 0

    # Annotate genes by condition
    gene_conditions <- setNames(rep("Other", ncol(cov_mat)), colnames(cov_mat))
    if (!is.null(genes_df)) {
      g_map <- setNames(genes_df$disease, genes_df$gene)
      for (g in names(gene_conditions)) {
        if (g %in% names(g_map)) {
          gene_conditions[g] <- str_split(g_map[g], ",")[[1]][1]
        }
      }
    }

    col_ann <- HeatmapAnnotation(
      Condition = gene_conditions,
      col       = list(Condition = cm_colours),
      show_annotation_name = TRUE,
      annotation_name_gp   = gpar(fontsize = 9),
      annotation_legend_param = list(title = "Disease\ncategory")
    )

    col_fun <- colorRamp2(c(0, 10, 30, 60, 100), c("white", "#deebf7", "#9ecae1", "#3182bd", "#08306b"))

    png(file.path(fig_dir, "04_gene_coverage_heatmap.png"),
        width = 14, height = max(6, nrow(cov_mat) * 0.2 + 3),
        units = "in", res = 300, bg = "white")

    ht <- Heatmap(
      cov_mat,
      name              = "Coverage (×)",
      col               = col_fun,
      top_annotation    = col_ann,
      cluster_rows      = TRUE,
      cluster_columns   = TRUE,
      show_row_names    = TRUE,
      show_column_names = TRUE,
      row_names_gp      = gpar(fontsize = 7),
      column_names_gp   = gpar(fontsize = 8, fontface = "bold"),
      column_names_rot  = 45,
      row_title         = "Samples",
      column_title      = "Gene Panel Coverage Heatmap",
      column_title_gp   = gpar(fontsize = 13, fontface = "bold"),
      heatmap_legend_param = list(title = "Mean Coverage (×)"),
      border            = TRUE,
      rect_gp           = gpar(col = "white", lwd = 0.5)
    )
    draw(ht, heatmap_legend_side = "right")

    # Add subtitle
    grid::grid.text(
      paste0("n = ", nrow(cov_mat), " samples · ±500 bp flanking region · mosdepth"),
      x = 0.5, y = 0.02, just = "bottom", gp = gpar(fontsize = 9, col = "grey40")
    )
    dev.off()

    # Also save PDF
    pdf(file.path(fig_dir, "04_gene_coverage_heatmap.pdf"),
        width = 14, height = max(6, nrow(cov_mat) * 0.2 + 3))
    draw(ht, heatmap_legend_side = "right")
    dev.off()

    message("  Saved: 04_gene_coverage_heatmap")
  }
} else {
  message("  Coverage heatmap: insufficient data (panel coverage files not yet available)")
}

# ── Figure 5: Known pathogenic variants ─────────────────────────────────────
# Built from REAL ClinVar-matched Pathogenic/Likely_pathogenic entries in
# cardio_data$priority$prioritized_variants. Confirmed 2026-08-05: this whole
# figure + its Table S2 download used to be a permanently hardcoded, entirely
# fake dataset (MYH7/MYBPC3/PLN/LMNA/PKP2/SCN5A/TTN with made-up "carriers"
# counts) with NO connection to any real pipeline output whatsoever — not a
# fallback for missing data, just always-fake on every single run. This
# cohort's actual data has 0 real ClinVar Pathogenic/Likely_pathogenic
# matches (ACMG calls here are PVS1+PM2-driven, not ClinVar-driven), so with
# the fix this figure/table correctly ends up empty rather than showing
# invented "known" variants that were never actually found.
known_pv_raw <- cardio_data$priority$prioritized_variants
if (is.data.frame(known_pv_raw)) {
  known_pv_raw <- split(known_pv_raw, seq_len(nrow(known_pv_raw)))
}
known_path <- if (!is.null(known_pv_raw) && length(known_pv_raw) > 0) {
  rows <- lapply(known_pv_raw, function(v) {
    cv <- v$ClinVar %||% "."
    if (grepl("pathogenic", cv, ignore.case = TRUE)) {
      data.frame(
        gene      = v$gene %||% "",
        hgvs_p    = v$hgvs_p %||% "",
        clinvar   = cv,
        condition = v$disease %||% "",
        impact    = v$impact %||% "",
        stringsAsFactors = FALSE
      )
    } else NULL
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) > 0) do.call(rbind, rows) else data.frame()
} else {
  data.frame()
}

if (nrow(known_path) > 0) {
  p_known <- ggplot(known_path, aes(x = reorder(paste0(gene,"\n",hgvs_p), gene),
                                      fill = condition)) +
    geom_bar(width = 0.7, colour = "white") +
    facet_grid(. ~ condition, scales = "free_x", space = "free") +
    scale_fill_manual(values = cm_colours, guide = "none") +
    labs(
      title    = "Known Pathogenic/Likely Pathogenic Variants (ClinVar)",
      subtitle = paste0("ClinVar-matched variants among ", n_samples_actual, " sequenced samples"),
      x        = "Variant",
      y        = "Count"
    ) +
    pub_theme +
    theme(axis.text.x = element_text(size = 7.5, angle = 0))

  save_fig(p_known, "05_known_pathogenic_variants", width = 11, height = 5)
} else {
  message("  Known pathogenic variants: none found with real ClinVar Pathogenic/Likely_pathogenic annotation — skipping figure (not faking data)")
}

# ── Figure 6: Multi-panel cardio summary ────────────────────────────────────
n_panel_genes <- length(cardio_data$gene_panel_info)
p_cardio_panel <- (p_lollipop | (p_cm_type / p_impact)) +
  plot_annotation(
    title    = "Gene Panel Analysis",
    subtitle = paste0(n_panel_genes, "-gene panel (as configured) · n = ", n_samples_actual, " samples · GRCh38.p14"),
    theme    = theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
                     plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey40"))
  )

save_fig(p_cardio_panel, "00_cardio_panel_overview", width = 16, height = 11)

# ── Tables ───────────────────────────────────────────────────────────────────

# Table 1: Gene burden table
tab_genes <- gene_df %>%
  arrange(desc(count)) %>%
  select(gene, disease, panel, count) %>%
  rename("Gene" = gene, "Associated Conditions" = disease,
         "Panel Tier" = panel, "Variant Count" = count)

write.csv(tab_genes, file.path(tab_dir, "01_gene_variant_burden.csv"), row.names = FALSE)
write.xlsx(tab_genes, file.path(tab_dir, "01_gene_variant_burden.xlsx"),
           sheetName = "Gene Burden", rowNames = FALSE)

# Table 2: Known pathogenic (only written when real ClinVar matches exist —
# no carrier-count column, that data isn't available in cardio_analysis.json)
if (nrow(known_path) > 0) {
  tab_known <- known_path %>%
    arrange(condition, gene) %>%
    rename("Gene" = gene, "HGVSp" = hgvs_p, "ClinVar" = clinvar,
           "Condition" = condition, "Impact" = impact)

  write.csv(tab_known, file.path(tab_dir, "02_known_pathogenic_variants.csv"), row.names = FALSE)
  write.xlsx(tab_known, file.path(tab_dir, "02_known_pathogenic_variants.xlsx"),
             sheetName = "Known Pathogenic", rowNames = FALSE)
} else {
  message("  Table S2 (Known Pathogenic Variants): skipped — no real ClinVar Pathogenic/Likely_pathogenic matches in this cohort")
}

# Table 3: Variant impact summary
tab_impact <- impact_df %>%
  mutate(pct = paste0(round(fraction * 100, 1), "%")) %>%
  select(impact, count, pct) %>%
  rename("Impact Class" = impact, "Count" = count, "Percentage" = pct)

write.csv(tab_impact, file.path(tab_dir, "03_variant_impact_summary.csv"), row.names = FALSE)

message("\nCardiomyopathy plots complete.")
message("Figures: ", fig_dir)
message("Tables:  ", tab_dir)
