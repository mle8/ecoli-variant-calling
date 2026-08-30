# ================================================================
# DviONT Minimap2 vs Winnowmap analysis
# Threshold = NONE only
#
# Main comparison:
#   R9 hac / R9 fast: Minimap2 map-ont vs Winnowmap
#   R10 simplex / mixed / duplex: Minimap2 lr:hq vs Winnowmap
#
# ANI levels are pooled.
# SNP and INDEL are analyzed as separate hypothesis families.
#
# Outputs:
#   - Full supplemental comparison table
#   - Main summary table
#   - Heatmap data table
#   - SNP and INDEL heatmaps
#   - Combined faceted heatmap
#   - Excel workbook and CSV files
# ================================================================

# Install once if needed:
# install.packages(c(
#   "readxl", "dplyr", "tidyr", "purrr",
#   "ggplot2", "writexl", "scales"
# ))

library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(writexl)
library(scales)


# ================================================================
# 1. LOAD DATA
# ================================================================

input_file <- "all_callers_aligners_results.xlsx"

dat <- read_excel(input_file) %>%
  filter(Threshold == "NONE") %>%
  mutate(F1 = as.numeric(F1))


# Keep these labels exactly as defined here.
caller_labels <- c(
  Clair3_R10_bac = "Clair3-R10-bacteria",
  Clair3_R9      = "Clair3-R9",
  Clair3_R10     = "Clair3-R10",
  deepvariant    = "DeepVariant"
)

tier_labels <- c(
  R9_hac       = "R9 hac",
  R9_fast      = "R9 fast",
  R10_simplex  = "R10 simplex",
  R10_duplex   = "R10 duplex",
  R10_mixed    = "R10 mixed"
)

aligner_labels <- c(
  `minimap2_map-ont` = "map-ont",
  `minimap2_lr:hq`   = "lr:hq",
  winnowmap          = "Winnowmap"
)

analysis_callers <- c(
  "Clair3_R10_bac",
  "Clair3_R10",
  "Clair3_R9",
  "deepvariant"
)

analysis_tiers <- c(
  "R9_fast",
  "R9_hac",
  "R10_simplex",
  "R10_mixed",
  "R10_duplex"
)


# ================================================================
# 2. SANITY CHECKS
# ================================================================

cat("\nRows after Threshold == NONE filter:", nrow(dat), "\n\n")

print(table(dat$Tier, useNA = "ifany"))
print(table(dat$Caller, useNA = "ifany"))
print(table(dat$Aligner, useNA = "ifany"))
print(table(dat$VCF_Type, useNA = "ifany"))


# ================================================================
# 3. DEFINE THE MINIMAP2 PRESET USED FOR EACH READ PROFILE
# ================================================================

# R9 profiles use map-ont.
# R10 profiles use lr:hq.
preset_by_tier <- c(
  R9_hac       = "minimap2_map-ont",
  R9_fast      = "minimap2_map-ont",
  R10_simplex  = "minimap2_lr:hq",
  R10_mixed    = "minimap2_lr:hq",
  R10_duplex   = "minimap2_lr:hq"
)


# ================================================================
# 4. HELPER FUNCTION FOR ONE PAIRED COMPARISON
# ================================================================

run_paired_comparison <- function(data_subset, minimap2_aligner) {

  paired_long <- data_subset %>%
    filter(
      Aligner %in% c(minimap2_aligner, "winnowmap")
    ) %>%
    select(Sample, Aligner, F1) %>%
    distinct()

  duplicate_check <- paired_long %>%
    count(Sample, Aligner, name = "n_rows") %>%
    filter(n_rows > 1)

  if (nrow(duplicate_check) > 0) {
    stop(
      paste0(
        "Duplicate F1 rows remain within a single Sample × Aligner comparison. ",
        "Inspect the source rows before continuing."
      )
    )
  }

  wide <- paired_long %>%
    pivot_wider(
      names_from = Aligner,
      values_from = F1
    )

  # Return an empty row if one of the required columns is absent.
  if (!all(c(minimap2_aligner, "winnowmap") %in% names(wide))) {
    return(
      tibble(
        n = 0,
        median_F1_Minimap2 = NA_real_,
        median_F1_Winnowmap = NA_real_,
        median_delta_F1 = NA_real_,
        mean_delta_F1 = NA_real_,
        q1_delta_F1 = NA_real_,
        q3_delta_F1 = NA_real_,
        Minimap2_wins = NA_integer_,
        ties = NA_integer_,
        Winnowmap_wins = NA_integer_,
        wilcoxon_W = NA_real_,
        raw_p = NA_real_
      )
    )
  }

  paired <- wide %>%
    drop_na(all_of(c(minimap2_aligner, "winnowmap")))

  x <- paired[[minimap2_aligner]]
  y <- paired[["winnowmap"]]
  delta <- x - y

  if (length(delta) == 0) {
    return(
      tibble(
        n = 0,
        median_F1_Minimap2 = NA_real_,
        median_F1_Winnowmap = NA_real_,
        median_delta_F1 = NA_real_,
        mean_delta_F1 = NA_real_,
        q1_delta_F1 = NA_real_,
        q3_delta_F1 = NA_real_,
        Minimap2_wins = NA_integer_,
        ties = NA_integer_,
        Winnowmap_wins = NA_integer_,
        wilcoxon_W = NA_real_,
        raw_p = NA_real_
      )
    )
  }

  if (all(delta == 0)) {
    test_W <- 0
    test_p <- 1
  } else {
    test <- wilcox.test(
      x,
      y,
      paired = TRUE,
      alternative = "two.sided",
      exact = FALSE,
      conf.int = FALSE
    )

    test_W <- unname(test$statistic)
    test_p <- test$p.value
  }

  tibble(
    n = length(delta),
    median_F1_Minimap2 = median(x),
    median_F1_Winnowmap = median(y),
    median_delta_F1 = median(delta),
    mean_delta_F1 = mean(delta),
    q1_delta_F1 = quantile(delta, 0.25, names = FALSE),
    q3_delta_F1 = quantile(delta, 0.75, names = FALSE),
    Minimap2_wins = sum(delta > 0),
    ties = sum(delta == 0),
    Winnowmap_wins = sum(delta < 0),
    wilcoxon_W = test_W,
    raw_p = test_p
  )
}


# ================================================================
# 5. RUN ALL MAIN MINIMAP2 VS WINNOWMAP COMPARISONS
# ================================================================

comparison_grid <- tidyr::crossing(
  Tier = analysis_tiers,
  Caller = analysis_callers,
  VCF_Type = c("SNP", "INDEL")
) %>%
  mutate(
    Minimap2_aligner = unname(preset_by_tier[Tier])
  )


main_results <- pmap_dfr(
  comparison_grid,
  function(Tier, Caller, VCF_Type, Minimap2_aligner) {

    subset_data <- dat %>%
      filter(
        .data$Tier == .env$Tier,
        .data$Caller == .env$Caller,
        .data$VCF_Type == .env$VCF_Type
      )

    result <- run_paired_comparison(
      data_subset = subset_data,
      minimap2_aligner = Minimap2_aligner
    )

    bind_cols(
      tibble(
        Tier = Tier,
        Caller = Caller,
        VCF_Type = VCF_Type,
        Minimap2_aligner = Minimap2_aligner
      ),
      result
    )
  }
)


# ================================================================
# 6. ADJUST P VALUES
#
# Holm adjustment is applied separately to:
#   - the 20 SNP comparisons
#   - the 20 INDEL comparisons
# ================================================================

main_results <- main_results %>%
  group_by(VCF_Type) %>%
  mutate(
    adjusted_p_Holm = p.adjust(raw_p, method = "holm")
  ) %>%
  ungroup() %>%
  mutate(
    Tier_label = recode(Tier, !!!tier_labels),
    Caller_label = recode(Caller, !!!caller_labels),
    Minimap2_preset = recode(
      Minimap2_aligner,
      !!!aligner_labels
    ),

    median_delta_percentage_points = median_delta_F1 * 100,
    q1_delta_percentage_points = q1_delta_F1 * 100,
    q3_delta_percentage_points = q3_delta_F1 * 100,

    raw_significant = !is.na(raw_p) & raw_p < 0.05,
    Holm_significant = !is.na(adjusted_p_Holm) &
      adjusted_p_Holm < 0.05,

    direction = case_when(
      is.na(median_delta_F1) ~ NA_character_,
      median_delta_F1 > 0 ~ "Minimap2 higher",
      median_delta_F1 < 0 ~ "Winnowmap higher",
      TRUE ~ "Median delta = 0"
    ),

    significance_symbol = case_when(
      Holm_significant ~ "**",
      raw_significant ~ "*",
      TRUE ~ ""
    )
  )


# ================================================================
# 7. FULL SUPPLEMENTAL TABLE
#
# One row per:
#   read profile × caller × variant class
#
# Total expected rows = 5 × 4 × 2 = 40
# ================================================================

supplemental_table <- main_results %>%
  select(
    VCF_Type,
    Tier_label,
    Caller_label,
    Minimap2_preset,
    n,
    median_F1_Minimap2,
    median_F1_Winnowmap,
    median_delta_F1,
    mean_delta_F1,
    q1_delta_F1,
    q3_delta_F1,
    median_delta_percentage_points,
    Minimap2_wins,
    ties,
    Winnowmap_wins,
    wilcoxon_W,
    raw_p,
    adjusted_p_Holm,
    raw_significant,
    Holm_significant,
    direction
  ) %>%
  arrange(
    factor(VCF_Type, levels = c("SNP", "INDEL")),
    factor(
      Caller_label,
      levels = c(
        "Clair3-R10-bacteria",
        "Clair3-R10",
        "Clair3-R9",
        "DeepVariant"
      )
    ),
    factor(
      Tier_label,
      levels = c(
        "R9 fast",
        "R9 hac",
        "R10 simplex",
        "R10 mixed",
        "R10 duplex"
      )
    )
  )


# ================================================================
# 8. MAIN SUMMARY TABLE
#
# Summarizes the four caller-level comparisons within each
# read profile and variant class.
# ================================================================

main_summary_table <- main_results %>%
  group_by(
    VCF_Type,
    Tier_label,
    Minimap2_preset
  ) %>%
  summarise(
    caller_comparisons = n(),

    raw_significant_Minimap2_higher =
      sum(raw_significant & median_delta_F1 > 0, na.rm = TRUE),

    raw_significant_Winnowmap_higher =
      sum(raw_significant & median_delta_F1 < 0, na.rm = TRUE),

    raw_not_significant =
      sum(!raw_significant, na.rm = TRUE),

    Holm_significant_Minimap2_higher =
      sum(Holm_significant & median_delta_F1 > 0, na.rm = TRUE),

    Holm_significant_Winnowmap_higher =
      sum(Holm_significant & median_delta_F1 < 0, na.rm = TRUE),

    Holm_not_significant =
      sum(!Holm_significant, na.rm = TRUE),

    minimum_median_delta_percentage_points =
      min(median_delta_percentage_points, na.rm = TRUE),

    maximum_median_delta_percentage_points =
      max(median_delta_percentage_points, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  arrange(
    factor(VCF_Type, levels = c("SNP", "INDEL")),
    factor(
      Tier_label,
      levels = c(
        "R9 fast",
        "R9 hac",
        "R10 simplex",
        "R10 mixed",
        "R10 duplex"
      )
    )
  )


# ================================================================
# 9. HEATMAP DATA
# ================================================================

heatmap_data <- main_results %>%
  mutate(
    # Desired left-to-right order
    Tier_label = factor(
      Tier_label,
      levels = c(
        "R9 fast",
        "R9 hac",
        "R10 simplex",
        "R10 mixed",
        "R10 duplex"
      )
    ),

    # Reverse factor levels so the desired first caller appears at top
    Caller_label = factor(
      Caller_label,
      levels = rev(c(
        "Clair3-R10-bacteria",
        "Clair3-R10",
        "Clair3-R9",
        "DeepVariant"
      ))
    ),

    VCF_Type = factor(
      VCF_Type,
      levels = c("SNP", "INDEL")
    ),

    tile_label = paste0(
      sprintf("%.3f", median_delta_percentage_points),
      significance_symbol
    )
  )


# ================================================================
# 10. HEATMAP
#
# Color meaning:
#   light pink   = favors Winnowmap
#   near-white   = little or no difference
#   light purple = favors Minimap2
#
# Tile value:
#   median paired delta F1 in percentage points
#
# Significance:
#   * raw p < 0.05
#   † Holm-adjusted p < 0.05
# ================================================================

max_abs_delta <- max(
  abs(heatmap_data$median_delta_percentage_points),
  na.rm = TRUE
)

heatmap_plot <- ggplot(
  heatmap_data,
  aes(
    x = Tier_label,
    y = Caller_label,
    fill = median_delta_percentage_points
  )
) +
  geom_tile(
    color = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(label = tile_label),
    size = 3.5
  ) +
  facet_wrap(
    ~ VCF_Type,
    ncol = 1
  ) +
  scale_fill_gradient2(
    low = "#E88932",
    mid = "#F5F5F5",
    high = "#2F6FB3",
    midpoint = 0,
    trans = scales::pseudo_log_trans(
      sigma = 0.01,
      base = 10
    ),
    limits = c(-max_abs_delta, max_abs_delta),
    oob = squish,
    name = "Median paired\nΔF1 (percentage points)"
  ) +
  guides(
    fill = guide_colorbar(
      barheight = grid::unit(4.8, "cm"),
      barwidth = grid::unit(0.7, "cm"),
      title.position = "top"
    )
  ) +
  labs(
    title = "Minimap2 versus Winnowmap across read profiles",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),
    axis.text.y = element_text(
      face = "bold"
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    plot.title = element_text(
      face = "bold"
    ),
    plot.caption = element_text(
      hjust = 0,
      size = 9,
      margin = margin(t = 10)
    ),
    legend.position = "right"
  )


print(heatmap_plot)


# Save combined heatmap
ggsave(
  filename = "Minimap2_vs_Winnowmap_heatmap_combined_orange.png",
  plot = heatmap_plot,
  width = 10,
  height = 8,
  dpi = 300
)

ggsave(
  filename = "Minimap2_vs_Winnowmap_heatmap_combined_orange.pdf",
  plot = heatmap_plot,
  width = 10,
  height = 8
)


# Optional separate SNP and INDEL heatmaps
snp_heatmap <- heatmap_plot %+%
  filter(heatmap_data, VCF_Type == "SNP") +
  facet_null() +
  labs(
    title = "SNP performance: Minimap2 versus Winnowmap"
  )

indel_heatmap <- heatmap_plot %+%
  filter(heatmap_data, VCF_Type == "INDEL") +
  facet_null() +
  labs(
    title = "INDEL performance: Minimap2 versus Winnowmap"
  )

ggsave(
  filename = "Minimap2_vs_Winnowmap_heatmap_SNP.png",
  plot = snp_heatmap,
  width = 10,
  height = 4.5,
  dpi = 300
)

ggsave(
  filename = "Minimap2_vs_Winnowmap_heatmap_INDEL.png",
  plot = indel_heatmap,
  width = 10,
  height = 4.5,
  dpi = 300
)


# ================================================================
# 11. EXPORT TABLES
# ================================================================

write.csv(
  supplemental_table,
  "Supplemental_Minimap2_vs_Winnowmap_full_results.csv",
  row.names = FALSE
)

write.csv(
  main_summary_table,
  "Main_Minimap2_vs_Winnowmap_summary.csv",
  row.names = FALSE
)

write.csv(
  heatmap_data %>%
    mutate(
      Tier_label = as.character(Tier_label),
      Caller_label = as.character(Caller_label),
      VCF_Type = as.character(VCF_Type)
    ),
  "Minimap2_vs_Winnowmap_heatmap_data.csv",
  row.names = FALSE
)

write_xlsx(
  list(
    Main_Summary = main_summary_table,
    Supplemental_Full_Results = supplemental_table,
    Heatmap_Data = heatmap_data %>%
      mutate(
        Tier_label = as.character(Tier_label),
        Caller_label = as.character(Caller_label),
        VCF_Type = as.character(VCF_Type)
      )
  ),
  path = "Minimap2_vs_Winnowmap_analysis_tables.xlsx"
)


# ================================================================
# 12. PRINT RESULTS
# ================================================================

cat("\n\nMAIN SUMMARY TABLE\n")
print(main_summary_table, n = Inf)

cat("\n\nSUPPLEMENTAL FULL RESULTS\n")
print(supplemental_table, n = Inf)

cat("\nExpected supplemental rows: 40\n")
cat("Observed supplemental rows:", nrow(supplemental_table), "\n")


# ================================================================
# 13. SAVE SESSION INFORMATION
# ================================================================

capture.output(
  sessionInfo(),
  file = "R_sessionInfo_Minimap2_vs_Winnowmap.txt"
)
