#!/usr/bin/env Rscript
# =============================================================================
# 01_qc_plots.R — Publication-ready QC figures
# IJN Cardiomyopathy WGS Pipeline
# Outputs: PNG (300 DPI) + PDF (vector) in results/01_qc/figures/
#          Tables as CSV + XLSX in results/01_qc/tables/
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
  library(ggpubr)
  library(scales)
  library(viridis)
  library(ggrepel)
  library(RColorBrewer)
  library(cowplot)
  library(openxlsx)
})

# ── Parse arguments ─────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
results_dir <- ifelse(length(args) >= 1, args[1], "results")
fig_dir     <- file.path(results_dir, "01_qc", "figures")
tab_dir     <- file.path(results_dir, "01_qc", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ── Publication theme ─────────────────────────────────────────────────────────
pub_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle   = element_text(size = 10, hjust = 0.5, colour = "grey40"),
    axis.text       = element_text(size = 10, colour = "black"),
    axis.title      = element_text(size = 11, face = "bold"),
    axis.line       = element_line(colour = "black", linewidth = 0.5),
    axis.ticks      = element_line(colour = "black", linewidth = 0.4),
    legend.title    = element_text(size = 10, face = "bold"),
    legend.text     = element_text(size = 9),
    legend.key.size = unit(0.4, "cm"),
    strip.text      = element_text(size = 10, face = "bold"),
    strip.background= element_rect(fill = "grey95", colour = "grey80"),
    panel.grid.major= element_line(colour = "grey93", linewidth = 0.3),
    panel.grid.minor= element_blank(),
    plot.margin     = margin(10, 15, 10, 10)
  )

# Save figure helper: PNG (300 DPI) + PDF
save_fig <- function(p, name, width = 10, height = 6) {
  base <- file.path(fig_dir, name)
  ggsave(paste0(base, ".png"), p, width = width, height = height,
         dpi = 300, bg = "white")
  ggsave(paste0(base, ".pdf"), p, width = width, height = height,
         device = cairo_pdf)
  message("  Saved: ", name, ".png / .pdf")
}

# ── Load QC data ─────────────────────────────────────────────────────────────
load_qc_json <- function(json_path) {
  if (!file.exists(json_path)) return(NULL)
  jsonlite::fromJSON(json_path, simplifyDataFrame = TRUE)
}

qc_json <- file.path(results_dir, "qc_summary.json")
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  install.packages("jsonlite", repos = "https://cloud.r-project.org", quiet = TRUE)
}

qc_data <- load_qc_json(qc_json)

# Build per-sample dataframe
build_sample_df <- function(qc_data) {
  if (is.null(qc_data) || is.null(qc_data$samples)) {
    # Fallback: scan flagstat/mosdepth files directly
    flagstat_files <- list.files(file.path(results_dir, "coverage", "flagstat"),
                                 pattern = "\\.flagstat\\.txt$", full.names = TRUE)
    mosdepth_files <- list.files(file.path(results_dir, "coverage"),
                                 pattern = "\\.mosdepth\\.summary\\.txt$", full.names = TRUE)

    if (length(flagstat_files) == 0) return(NULL)

    parse_flagstat <- function(f) {
      lines <- readLines(f)
      total <- as.numeric(gsub(" .*", "", grep("in total", lines, value = TRUE)[1]))
      mapped_line <- grep("mapped \\(", lines, value = TRUE)[1]
      mapped <- as.numeric(gsub(" .*", "", mapped_line))
      rate <- round(mapped / total * 100, 2)
      sid <- gsub("\\.flagstat\\.txt$", "", basename(f))
      data.frame(sample_id = sid, total_reads = total, mapped_reads = mapped,
                 mapping_rate = rate, stringsAsFactors = FALSE)
    }

    parse_mosdepth <- function(f) {
      df <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      genome_row <- df[grepl("total|genome", df[,1], ignore.case = TRUE), ]
      if (nrow(genome_row) == 0) genome_row <- df[1, ]
      sid <- gsub("\\.mosdepth\\.summary\\.txt$", "", basename(f))
      data.frame(sample_id = sid,
                 mean_coverage = as.numeric(genome_row$mean[1]),
                 stringsAsFactors = FALSE)
    }

    flag_df <- do.call(rbind, lapply(flagstat_files, parse_flagstat))
    if (length(mosdepth_files) > 0) {
      msd_df <- do.call(rbind, lapply(mosdepth_files, parse_mosdepth))
      return(merge(flag_df, msd_df, by = "sample_id", all = TRUE))
    }
    return(flag_df)
  }

  # Parse from JSON
  sample_names <- names(qc_data$samples)
  rows <- lapply(sample_names, function(s) {
    sd <- qc_data$samples[[s]]
    data.frame(
      sample_id     = s,
      total_reads   = sd$flagstat$total_reads %||% NA,
      mapped_reads  = sd$flagstat$mapped_reads %||% NA,
      mapping_rate  = sd$flagstat$mapping_rate_pct %||% NA,
      mean_coverage = sd$coverage$mean_coverage %||% NA,
      read_n50      = sd$nanostat$`read_n50_(bp)` %||% NA,
      mean_read_len = sd$nanostat$mean_read_length %||% NA,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

`%||%` <- function(a, b) if (!is.null(a) && !is.na(a) && length(a) > 0) a else b

df <- build_sample_df(qc_data)

if (is.null(df) || nrow(df) == 0) {
  message("No QC data found yet — generating placeholder plots")
  df <- data.frame(
    sample_id    = paste0("HG", sprintf("%05d", 1:10)),
    total_reads  = runif(10, 2e6, 8e6),
    mapping_rate = runif(10, 95, 99.9),
    mean_coverage= runif(10, 25, 45),
    read_n50     = runif(10, 12000, 20000),
    stringsAsFactors = FALSE
  )
  message("  (using simulated data — run after pipeline completes)")
}

df <- df %>%
  arrange(sample_id) %>%
  mutate(
    cov_class = case_when(
      mean_coverage < 10 ~ "< 10× (LOW)",
      mean_coverage < 20 ~ "10–20×",
      mean_coverage < 30 ~ "20–30×",
      TRUE               ~ "≥ 30× (PASS)"
    ),
    map_class = case_when(
      mapping_rate < 90 ~ "< 90% (FAIL)",
      mapping_rate < 95 ~ "90–95%",
      TRUE              ~ "≥ 95% (PASS)"
    )
  )

cov_colours <- c(
  "< 10× (LOW)"  = "#d62728",
  "10–20×"       = "#ff7f0e",
  "20–30×"       = "#aec7e8",
  "≥ 30× (PASS)" = "#1f77b4"
)
map_colours <- c(
  "< 90% (FAIL)" = "#d62728",
  "90–95%"        = "#ff7f0e",
  "≥ 95% (PASS)" = "#2ca02c"
)

# ── Figure 1: Coverage per sample ───────────────────────────────────────────
p_cov <- ggplot(df, aes(x = reorder(sample_id, mean_coverage),
                         y = mean_coverage, fill = cov_class)) +
  geom_col(colour = "white", linewidth = 0.2) +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "#d62728",
             linewidth = 0.7) +
  geom_hline(yintercept = 30, linetype = "dashed", colour = "#2ca02c",
             linewidth = 0.7) +
  annotate("text", x = 0.5, y = 10.5, label = "Min 10×", hjust = 0,
           size = 3, colour = "#d62728", fontface = "italic") +
  annotate("text", x = 0.5, y = 30.5, label = "Target 30×", hjust = 0,
           size = 3, colour = "#2ca02c", fontface = "italic") +
  scale_fill_manual(values = cov_colours, name = "Coverage class") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  coord_flip() +
  labs(
    title    = "Mean Genome Coverage per Sample",
    subtitle = paste0("Reference: GRCh38.p14 | n = ", nrow(df), " samples | mosdepth"),
    x        = "Sample ID",
    y        = "Mean Coverage (×)"
  ) +
  pub_theme

save_fig(p_cov, "01_coverage_per_sample", width = 9, height = max(5, nrow(df) * 0.22 + 2))

# ── Figure 2: Mapping rate ───────────────────────────────────────────────────
p_map <- ggplot(df, aes(x = reorder(sample_id, mapping_rate),
                         y = mapping_rate, fill = map_class)) +
  geom_col(colour = "white", linewidth = 0.2) +
  geom_hline(yintercept = 95, linetype = "dashed", colour = "#2ca02c",
             linewidth = 0.7) +
  geom_hline(yintercept = 90, linetype = "dashed", colour = "#ff7f0e",
             linewidth = 0.7) +
  scale_fill_manual(values = map_colours, name = "Mapping class") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.03))) +
  coord_flip() +
  labs(
    title    = "Read Mapping Rate per Sample",
    subtitle = "minimap2 (map-hifi) or BWA-MEM2 → GRCh38.p14",
    x        = "Sample ID",
    y        = "Mapping Rate (%)"
  ) +
  pub_theme

save_fig(p_map, "02_mapping_rate", width = 9, height = max(5, nrow(df) * 0.22 + 2))

# ── Figure 3: Read length distribution (PacBio) ─────────────────────────────
if (!all(is.na(df$read_n50))) {
  df_len <- df %>% filter(!is.na(read_n50))

  p_len <- ggplot(df_len, aes(y = reorder(sample_id, read_n50))) +
    geom_col(aes(x = read_n50 / 1000, fill = "Read N50"), alpha = 0.8,
             colour = "white", linewidth = 0.2) +
    geom_col(aes(x = mean_read_len / 1000, fill = "Mean Read Length"), alpha = 0.6,
             colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = c("Read N50" = "#2171b5", "Mean Read Length" = "#6baed6"),
                      name = "Metric") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(
      title    = "PacBio HiFi Read Length Statistics",
      subtitle = "N50 and mean read length (NanoStat)",
      x        = "Read Length (kb)",
      y        = "Sample ID"
    ) +
    pub_theme

  save_fig(p_len, "03_read_length_pacbio", width = 9, height = max(5, nrow(df_len) * 0.22 + 2))
}

# ── Figure 4: Coverage vs mapping rate scatter ───────────────────────────────
if (!all(is.na(df$mapping_rate))) {
  p_scatter <- ggplot(df, aes(x = mapping_rate, y = mean_coverage,
                               colour = cov_class, label = sample_id)) +
    geom_point(size = 3, alpha = 0.85) +
    geom_text_repel(size = 2.5, max.overlaps = 20, colour = "black",
                    segment.colour = "grey60", box.padding = 0.3) +
    geom_hline(yintercept = 10, linetype = "dashed", colour = "#d62728", linewidth = 0.5) +
    geom_vline(xintercept = 90, linetype = "dashed", colour = "#d62728", linewidth = 0.5) +
    scale_colour_manual(values = cov_colours, name = "Coverage class") +
    scale_x_continuous(labels = function(x) paste0(x, "%")) +
    labs(
      title    = "Mapping Rate vs. Genome Coverage",
      subtitle = "Each point = one sample",
      x        = "Mapping Rate (%)",
      y        = "Mean Coverage (×)"
    ) +
    pub_theme

  save_fig(p_scatter, "04_coverage_vs_mapping", width = 9, height = 7)
}

# ── Figure 5: QC pass/fail summary ──────────────────────────────────────────
df_pass <- df %>% mutate(
  cov_pass = mean_coverage >= 10,
  map_pass = is.na(mapping_rate) | mapping_rate >= 90,
  overall  = cov_pass & map_pass,
  status   = ifelse(overall, "PASS", "FAIL")
)

pass_summary <- df_pass %>%
  summarise(
    Pass  = sum(status == "PASS"),
    Fail  = sum(status == "FAIL"),
    Total = n()
  ) %>%
  pivot_longer(c(Pass, Fail), names_to = "Status", values_to = "Count")

p_pass <- ggplot(pass_summary, aes(x = Status, y = Count, fill = Status)) +
  geom_col(width = 0.5, colour = "white") +
  geom_text(aes(label = Count), vjust = -0.5, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("PASS" = "#2ca02c", "FAIL" = "#d62728")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "QC Pass/Fail Summary",
    subtitle = paste0("Thresholds: Coverage ≥10× | Mapping rate ≥90% | n = ",
                      nrow(df_pass), " samples"),
    x        = "QC Status",
    y        = "Number of Samples"
  ) +
  pub_theme +
  theme(legend.position = "none")

save_fig(p_pass, "05_qc_pass_fail", width = 6, height = 5)

# ── Figure 6: Multi-panel QC summary ────────────────────────────────────────
p_multi <- (p_cov | p_map) +
  plot_annotation(
    title    = "Whole Genome Sequencing — Quality Control Summary",
    subtitle = paste0("n = ", nrow(df), " samples · GRCh38.p14"),
    theme    = theme(
      plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, colour = "grey40")
    )
  )

save_fig(p_multi, "00_QC_overview", width = 16, height = max(6, nrow(df) * 0.18 + 3))

# ── Tables ───────────────────────────────────────────────────────────────────

# Table 1: Per-sample QC summary
tab1 <- df_pass %>%
  mutate(
    total_reads   = formatC(total_reads, format = "d", big.mark = ","),
    mean_coverage = paste0(round(mean_coverage, 1), "×"),
    mapping_rate  = ifelse(!is.na(mapping_rate), paste0(round(mapping_rate, 1), "%"), "N/A"),
    read_n50      = ifelse(!is.na(read_n50), paste0(round(read_n50 / 1000, 1), " kb"), "N/A")
  ) %>%
  select(sample_id, total_reads, read_n50, mean_coverage, mapping_rate, status) %>%
  rename(
    "Sample ID"      = sample_id,
    "Total Reads"    = total_reads,
    "Read N50"       = read_n50,
    "Mean Coverage"  = mean_coverage,
    "Mapping Rate"   = mapping_rate,
    "QC Status"      = status
  )

write.csv(tab1, file.path(tab_dir, "01_per_sample_qc.csv"), row.names = FALSE)

# Excel with conditional formatting
wb <- createWorkbook()
addWorksheet(wb, "QC Summary")
writeDataTable(wb, "QC Summary", tab1, tableStyle = "TableStyleMedium9")
conditionalFormatting(wb, "QC Summary", cols = 6, rows = 2:(nrow(tab1)+1),
                      rule = "PASS", style = createStyle(bgFill = "#C6EFCE"))
conditionalFormatting(wb, "QC Summary", cols = 6, rows = 2:(nrow(tab1)+1),
                      rule = "FAIL", style = createStyle(bgFill = "#FFC7CE"))
saveWorkbook(wb, file.path(tab_dir, "01_per_sample_qc.xlsx"), overwrite = TRUE)

# Table 2: Cohort summary
tab2 <- data.frame(
  Metric  = c("Number of samples", "Mean coverage", "Min coverage", "Max coverage",
              "Mean mapping rate", "Samples PASS (≥10×)", "Samples FAIL (<10×)"),
  Value   = c(nrow(df),
              paste0(round(mean(df$mean_coverage, na.rm = TRUE), 1), "×"),
              paste0(round(min(df$mean_coverage, na.rm = TRUE), 1), "×"),
              paste0(round(max(df$mean_coverage, na.rm = TRUE), 1), "×"),
              paste0(round(mean(df$mapping_rate, na.rm = TRUE), 1), "%"),
              sum(df_pass$status == "PASS"),
              sum(df_pass$status == "FAIL"))
)
write.csv(tab2, file.path(tab_dir, "02_cohort_qc_summary.csv"), row.names = FALSE)

message("\nQC plots and tables complete.")
message("Figures: ", fig_dir)
message("Tables:  ", tab_dir)
