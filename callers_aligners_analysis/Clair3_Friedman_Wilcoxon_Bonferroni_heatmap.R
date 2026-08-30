# ================================================================
# DviONT Clair3 model comparison
# Friedman omnibus tests + paired Wilcoxon post hoc tests
# Bonferroni adjustment within each read-profile × variant-class family
#
# Input:
#   all_callers_aligners_results.xlsx
#
# Analysis configuration:
#   - Threshold = NONE
#   - All ANI bins pooled
#   - Three Clair3 models:
#       Clair3-R10-bacteria
#       Clair3-R10
#       Clair3-R9
#   - R9 fast and R9 hac use Minimap2 map-ont
#   - R10 simplex, mixed, and duplex use Minimap2 lr:hq
#   - SNP and INDEL analyzed separately
#
# Outputs:
#   - Friedman omnibus-test table
#   - Pairwise Wilcoxon post hoc table
#   - Heatmap data table
#   - Combined SNP/INDEL heatmap
#   - Separate SNP and INDEL heatmaps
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
  filter(
    Threshold == "NONE",
    Caller %in% c(
      "Clair3_R10_bac",
      "Clair3_R10",
      "Clair3_R9"
    )
  ) %>%
  mutate(F1 = as.numeric(F1))


# ================================================================
# 2. LABELS AND ANALYSIS ORDER
# ================================================================

caller_labels <- c(
  Clair3_R10_bac = "Clair3-R10-bacteria",
  Clair3_R10     = "Clair3-R10",
  Clair3_R9      = "Clair3-R9"
)

tier_labels <- c(
  R9_fast      = "R9 fast",
  R9_hac       = "R9 hac",
  R10_simplex  = "R10 simplex",
  R10_mixed    = "R10 mixed",
  R10_duplex   = "R10 duplex"
)

analysis_callers <- c(
  "Clair3_R10_bac",
  "Clair3_R10",
  "Clair3_R9"
)

analysis_tiers <- c(
  "R9_fast",
  "R9_hac",
  "R10_simplex",
  "R10_mixed",
  "R10_duplex"
)

variant_classes <- c(
  "SNP",
  "INDEL"
)

preset_by_tier <- c(
  R9_fast      = "minimap2_map-ont",
  R9_hac       = "minimap2_map-ont",
  R10_simplex  = "minimap2_lr:hq",
  R10_mixed    = "minimap2_lr:hq",
  R10_duplex   = "minimap2_lr:hq"
)


# ================================================================
# 3. KEEP THE FINAL ALIGNER CONFIGURATION
# ================================================================

dat_selected <- map_dfr(
  analysis_tiers,
  function(current_tier) {

    dat %>%
      filter(
        Tier == current_tier,
        Aligner == unname(preset_by_tier[current_tier])
      )
  }
)


# ================================================================
# 4. SANITY CHECKS
# ================================================================

cat("\nRows retained for Clair3 model analysis:", nrow(dat_selected), "\n\n")

cat("Selected aligners by read profile:\n")
print(
  dat_selected %>%
    distinct(Tier, Aligner) %>%
    arrange(factor(Tier, levels = analysis_tiers)),
  n = Inf
)

cat("\nRows per read profile × caller × variant class:\n")
print(
  dat_selected %>%
    count(Tier, Caller, VCF_Type) %>%
    arrange(
      factor(Tier, levels = analysis_tiers),
      factor(Caller, levels = analysis_callers),
      factor(VCF_Type, levels = variant_classes)
    ),
  n = Inf
)


# ================================================================
# 5. DEFINE THE THREE PAIRWISE COMPARISONS
#
# Delta F1 is always:
#   first model minus second model
#
# Positive values favor the first model named in the comparison.
# ================================================================

pairwise_comparisons <- tribble(
  ~model_1,          ~model_2,       ~comparison_label,
  "Clair3_R10_bac",  "Clair3_R10",   "Clair3-R10-bacteria − Clair3-R10",
  "Clair3_R10_bac",  "Clair3_R9",    "Clair3-R10-bacteria − Clair3-R9",
  "Clair3_R10",      "Clair3_R9",    "Clair3-R10 − Clair3-R9"
)


# ================================================================
# 6. ANALYZE ONE READ-PROFILE × VARIANT-CLASS FAMILY
#
# Steps:
#   1. Require one F1 value per Sample × Clair3 model.
#   2. Restrict the family to complete matched samples across all
#      three Clair3 models.
#   3. Run a Friedman omnibus test.
#   4. Run the three paired Wilcoxon signed-rank tests.
#   5. Apply Bonferroni correction to those three post hoc tests.
#
# Post hoc significance symbols are only assigned when the
# corresponding Friedman omnibus test is significant at p < 0.05.
# ================================================================

analyze_family <- function(data_subset, current_tier, current_vcf_type) {

  long <- data_subset %>%
    select(Sample, Caller, F1) %>%
    distinct()

  duplicate_check <- long %>%
    count(Sample, Caller, name = "n_rows") %>%
    filter(n_rows > 1)

  if (nrow(duplicate_check) > 0) {
    stop(
      paste0(
        "Duplicate Sample × Caller rows detected for ",
        current_tier,
        " / ",
        current_vcf_type,
        ". Inspect the source data before continuing."
      )
    )
  }

  wide <- long %>%
    pivot_wider(
      names_from = Caller,
      values_from = F1
    )

  missing_models <- setdiff(
    analysis_callers,
    names(wide)
  )

  if (length(missing_models) > 0) {
    stop(
      paste0(
        "Missing Clair3 model columns for ",
        current_tier,
        " / ",
        current_vcf_type,
        ": ",
        paste(missing_models, collapse = ", ")
      )
    )
  }

  complete_wide <- wide %>%
    drop_na(all_of(analysis_callers))

  n_complete <- nrow(complete_wide)

  if (n_complete < 2) {
    stop(
      paste0(
        "Fewer than two complete matched samples for ",
        current_tier,
        " / ",
        current_vcf_type,
        "."
      )
    )
  }

  complete_long <- complete_wide %>%
    pivot_longer(
      cols = all_of(analysis_callers),
      names_to = "Caller",
      values_to = "F1"
    )

  friedman_result <- friedman.test(
    F1 ~ Caller | Sample,
    data = complete_long
  )

  friedman_row <- tibble(
    Tier = current_tier,
    VCF_Type = current_vcf_type,
    n_complete = n_complete,
    friedman_chi_squared = unname(friedman_result$statistic),
    friedman_df = unname(friedman_result$parameter),
    friedman_p = friedman_result$p.value
  )

  pairwise_rows <- pmap_dfr(
    pairwise_comparisons,
    function(model_1, model_2, comparison_label) {

      x <- complete_wide[[model_1]]
      y <- complete_wide[[model_2]]
      delta <- x - y

      if (all(delta == 0)) {
        test_W <- 0
        test_p <- 1
      } else {
        test_result <- wilcox.test(
          x,
          y,
          paired = TRUE,
          alternative = "two.sided",
          exact = FALSE,
          conf.int = FALSE
        )

        test_W <- unname(test_result$statistic)
        test_p <- test_result$p.value
      }

      tibble(
        Tier = current_tier,
        VCF_Type = current_vcf_type,
        model_1 = model_1,
        model_2 = model_2,
        comparison_label = comparison_label,
        n = length(delta),
        median_F1_model_1 = median(x),
        median_F1_model_2 = median(y),
        median_delta_F1 = median(delta),
        mean_delta_F1 = mean(delta),
        q1_delta_F1 = quantile(
          delta,
          0.25,
          names = FALSE
        ),
        q3_delta_F1 = quantile(
          delta,
          0.75,
          names = FALSE
        ),
        model_1_wins = sum(delta > 0),
        ties = sum(delta == 0),
        model_2_wins = sum(delta < 0),
        wilcoxon_W = test_W,
        raw_p = test_p
      )
    }
  ) %>%
    mutate(
      adjusted_p_Bonferroni = p.adjust(
        raw_p,
        method = "bonferroni"
      )
    ) %>%
    left_join(
      friedman_row,
      by = c(
        "Tier",
        "VCF_Type"
      )
    )

  list(
    friedman = friedman_row,
    pairwise = pairwise_rows
  )
}


# ================================================================
# 7. RUN ALL 10 FRIEDMAN FAMILIES
#
# Five read profiles × two variant classes = 10 families.
# Each family contains three paired Clair3 models.
# ================================================================

analysis_grid <- crossing(
  Tier = analysis_tiers,
  VCF_Type = variant_classes
)

family_results <- pmap(
  analysis_grid,
  function(Tier, VCF_Type) {

    subset_data <- dat_selected %>%
      filter(
        .data$Tier == .env$Tier,
        .data$VCF_Type == .env$VCF_Type
      )

    analyze_family(
      data_subset = subset_data,
      current_tier = Tier,
      current_vcf_type = VCF_Type
    )
  }
)

friedman_results <- map_dfr(
  family_results,
  "friedman"
)

pairwise_results <- map_dfr(
  family_results,
  "pairwise"
)


# ================================================================
# 8. ADD DISPLAY LABELS AND SIGNIFICANCE FLAGS
# ================================================================

friedman_results <- friedman_results %>%
  mutate(
    Tier_label = recode(
      Tier,
      !!!tier_labels
    ),
    friedman_significant =
      !is.na(friedman_p) &
      friedman_p < 0.05
  ) %>%
  arrange(
    factor(
      VCF_Type,
      levels = variant_classes
    ),
    factor(
      Tier,
      levels = analysis_tiers
    )
  )

pairwise_results <- pairwise_results %>%
  mutate(
    Tier_label = recode(
      Tier,
      !!!tier_labels
    ),

    model_1_label = recode(
      model_1,
      !!!caller_labels
    ),

    model_2_label = recode(
      model_2,
      !!!caller_labels
    ),

    median_delta_percentage_points =
      median_delta_F1 * 100,

    q1_delta_percentage_points =
      q1_delta_F1 * 100,

    q3_delta_percentage_points =
      q3_delta_F1 * 100,

    friedman_significant =
      !is.na(friedman_p) &
      friedman_p < 0.05,

    raw_pairwise_significant =
      friedman_significant &
      !is.na(raw_p) &
      raw_p < 0.05,

    Bonferroni_significant =
      friedman_significant &
      !is.na(adjusted_p_Bonferroni) &
      adjusted_p_Bonferroni < 0.05,

    direction = case_when(
      is.na(median_delta_F1) ~ NA_character_,
      median_delta_F1 > 0 ~ paste0(
        model_1_label,
        " higher"
      ),
      median_delta_F1 < 0 ~ paste0(
        model_2_label,
        " higher"
      ),
      TRUE ~ "Median delta = 0"
    ),

    significance_symbol = case_when(
      Bonferroni_significant ~ "†",
      raw_pairwise_significant ~ "*",
      TRUE ~ ""
    )
  ) %>%
  arrange(
    factor(
      VCF_Type,
      levels = variant_classes
    ),
    factor(
      comparison_label,
      levels = pairwise_comparisons$comparison_label
    ),
    factor(
      Tier,
      levels = analysis_tiers
    )
  )


# ================================================================
# 9. HEATMAP DATA
# ================================================================

heatmap_data <- pairwise_results %>%
  mutate(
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

    comparison_label = factor(
      comparison_label,
      levels = rev(
        pairwise_comparisons$comparison_label
      )
    ),

    VCF_Type = factor(
      VCF_Type,
      levels = c(
        "SNP",
        "INDEL"
      )
    ),

    tile_label = paste0(
      sprintf(
        "%.3f",
        median_delta_percentage_points
      ),
      significance_symbol
    )
  )


# ================================================================
# 10. CREATE HEATMAP
#
# Color meaning:
#   pink       = second model has higher median paired F1
#   near-white = little or no difference
#   purple     = first model has higher median paired F1
#
# Tile values:
#   median paired delta F1 in percentage points
#
# Significance:
#   * raw paired Wilcoxon p < 0.05
#   † Bonferroni-adjusted paired Wilcoxon p < 0.05
#
# Pairwise significance symbols are only shown when the corresponding
# Friedman omnibus test is significant at p < 0.05.
# ================================================================

max_abs_delta <- max(
  abs(
    heatmap_data$median_delta_percentage_points
  ),
  na.rm = TRUE
)

heatmap_plot <- ggplot(
  heatmap_data,
  aes(
    x = Tier_label,
    y = comparison_label,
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
    low = "#E7A6C7",
    mid = "#FFF8FC",
    high = "#B9A6E8",
    midpoint = 0,
    trans = scales::pseudo_log_trans(
      sigma = 0.01,
      base = 10
    ),
    limits = c(
      -max_abs_delta,
      max_abs_delta
    ),
    oob = squish,
    name = paste0(
      "Median paired ΔF1\n",
      "(first − second; percentage points)"
    )
  ) +
  guides(
    fill = guide_colorbar(
      barheight = grid::unit(
        4.8,
        "cm"
      ),
      barwidth = grid::unit(
        0.7,
        "cm"
      ),
      title.position = "top"
    )
  ) +
  labs(
    title = "Clair3 model performance across read profiles",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(
    base_size = 11
  ) +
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

    legend.position = "right"
  )


print(heatmap_plot)


# ================================================================
# 11. SAVE HEATMAPS
# ================================================================

ggsave(
  filename = "Clair3_model_comparison_heatmap_combined.png",
  plot = heatmap_plot,
  width = 11,
  height = 7.5,
  dpi = 300
)

ggsave(
  filename = "Clair3_model_comparison_heatmap_combined.pdf",
  plot = heatmap_plot,
  width = 11,
  height = 7.5
)


snp_heatmap <- heatmap_plot %+%
  filter(
    heatmap_data,
    VCF_Type == "SNP"
  ) +
  facet_null() +
  labs(
    title = "SNP performance across Clair3 models"
  )

indel_heatmap <- heatmap_plot %+%
  filter(
    heatmap_data,
    VCF_Type == "INDEL"
  ) +
  facet_null() +
  labs(
    title = "INDEL performance across Clair3 models"
  )

ggsave(
  filename = "Clair3_model_comparison_heatmap_SNP.png",
  plot = snp_heatmap,
  width = 11,
  height = 4.5,
  dpi = 300
)

ggsave(
  filename = "Clair3_model_comparison_heatmap_INDEL.png",
  plot = indel_heatmap,
  width = 11,
  height = 4.5,
  dpi = 300
)


# ================================================================
# 12. EXPORT TABLES
# ================================================================

friedman_export <- friedman_results %>%
  select(
    VCF_Type,
    Tier_label,
    n_complete,
    friedman_chi_squared,
    friedman_df,
    friedman_p,
    friedman_significant
  )

pairwise_export <- pairwise_results %>%
  select(
    VCF_Type,
    Tier_label,
    comparison_label,
    n,
    model_1_label,
    model_2_label,
    median_F1_model_1,
    median_F1_model_2,
    median_delta_F1,
    mean_delta_F1,
    q1_delta_F1,
    q3_delta_F1,
    median_delta_percentage_points,
    q1_delta_percentage_points,
    q3_delta_percentage_points,
    model_1_wins,
    ties,
    model_2_wins,
    wilcoxon_W,
    raw_p,
    adjusted_p_Bonferroni,
    friedman_p,
    friedman_significant,
    raw_pairwise_significant,
    Bonferroni_significant,
    direction
  )

heatmap_export <- heatmap_data %>%
  select(
    VCF_Type,
    Tier_label,
    comparison_label,
    n,
    median_delta_percentage_points,
    raw_p,
    adjusted_p_Bonferroni,
    friedman_p,
    significance_symbol
  )

write_csv(
  friedman_export,
  "Clair3_Friedman_results.csv"
)

write_csv(
  pairwise_export,
  "Clair3_pairwise_Wilcoxon_Bonferroni_results.csv"
)

write_csv(
  heatmap_export,
  "Clair3_model_comparison_heatmap_data.csv"
)

write_xlsx(
  list(
    Friedman_omnibus = friedman_export,
    Pairwise_Wilcoxon = pairwise_export,
    Heatmap_data = heatmap_export
  ),
  path = "Clair3_model_statistical_analysis.xlsx"
)


# ================================================================
# 13. PRINT KEY RESULTS
# ================================================================

cat("\nFriedman omnibus results:\n")
print(
  friedman_export,
  n = Inf
)

cat("\nPairwise Wilcoxon results with Bonferroni adjustment:\n")
print(
  pairwise_export,
  n = Inf
)


# ================================================================
# 14. SAVE SESSION INFORMATION
# ================================================================

capture.output(
  sessionInfo(),
  file = "R_sessionInfo_Clair3_model_analysis.txt"
)
