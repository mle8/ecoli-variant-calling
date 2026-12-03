library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(stringr)
library(writexl)


# ================================================================
# 1. LOAD AND CLEAN DATA
# ================================================================

input_file <- "../results/evaluation/all_callers_aligners_results.xlsx"

dat <- read_excel(input_file) %>%
  filter(Threshold == "NONE") %>%
  mutate(
    Tier = factor(
      Tier,
      levels = c(
        "R9_hac",
        "R9_fast",
        "R10_simplex",
        "R10_duplex",
        "R10_mixed"
      )
    ),
    Caller = factor(
      Caller,
      levels = c(
        "Clair3_R10_bac",
        "Clair3_R9",
        "Clair3_R10",
        "deepvariant"
      )
    ),
    VCF_Type = factor(
      VCF_Type,
      levels = c("SNP", "INDEL")
    )
  )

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
  "Clair3_R9",
  "Clair3_R10",
  "deepvariant"
)


# Optional sanity checks
table(dat$Threshold)
table(dat$Tier, dat$Caller)
table(dat$Aligner)


# ================================================================
# 2. HELPER FUNCTIONS
# ================================================================

# Safely perform a paired Wilcoxon test.
paired_wilcox <- function(x, y) {
  
  keep <- complete.cases(x, y)
  x <- x[keep]
  y <- y[keep]
  
  delta <- x - y
  
  # wilcox.test can warn or fail when every difference is exactly zero.
  if (length(delta) == 0) {
    return(
      tibble(
        n = 0,
        wilcoxon_W = NA_real_,
        raw_p = NA_real_,
        median_A = NA_real_,
        median_B = NA_real_,
        median_delta = NA_real_,
        mean_delta = NA_real_,
        q1_delta = NA_real_,
        q3_delta = NA_real_,
        wins_A = NA_integer_,
        ties = NA_integer_,
        wins_B = NA_integer_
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
      zero.method = "pratt",
      conf.int = FALSE
    )
    
    test_W <- unname(test$statistic)
    test_p <- test$p.value
  }
  
  tibble(
    n = length(delta),
    wilcoxon_W = test_W,
    raw_p = test_p,
    median_A = median(x),
    median_B = median(y),
    median_delta = median(delta),
    mean_delta = mean(delta),
    q1_delta = quantile(delta, 0.25, names = FALSE),
    q3_delta = quantile(delta, 0.75, names = FALSE),
    wins_A = sum(delta > 0),
    ties = sum(delta == 0),
    wins_B = sum(delta < 0)
  )
}


# Assign direction after multiple-testing correction.
#
# The median paired delta may equal zero even when the Wilcoxon result
# is significant because many observations are tied. In that case,
# use the mean paired difference only to determine direction.
assign_direction <- function(
    p_value,
    median_delta,
    mean_delta,
    label_A,
    label_B
) {
  
  if (is.na(p_value)) {
    return(NA_character_)
  }
  
  if (p_value >= 0.05) {
    return("No significant difference")
  }
  
  direction_value <- ifelse(
    abs(median_delta) > 1e-15,
    median_delta,
    mean_delta
  )
  
  if (direction_value > 0) {
    paste0(label_A, " higher")
  } else if (direction_value < 0) {
    paste0(label_B, " higher")
  } else {
    "No directional difference"
  }
}


# ================================================================
# 3. R9 FRIEDMAN TEST
#
# Conditions:
#   Minimap2 map-ont
#   Minimap2 lr:hq
#   Winnowmap
#
# Separate tests for each:
#   read profile × caller/model × variant class
# ================================================================

r9_aligners <- c(
  "minimap2_map-ont",
  "minimap2_lr:hq",
  "winnowmap"
)

r9_data <- dat %>%
  filter(
    Tier %in% c("R9 hac", "R9 fast"),
    Caller %in% analysis_callers,
    Aligner %in% r9_aligners
  )


run_r9_friedman <- function(data_subset) {
  
  wide <- data_subset %>%
    select(Sample, Aligner, F1) %>%
    distinct() %>%
    pivot_wider(
      names_from = Aligner,
      values_from = F1
    ) %>%
    drop_na(all_of(r9_aligners))
  
  n <- nrow(wide)
  k <- length(r9_aligners)
  
  if (n == 0) {
    return(
      tibble(
        paired_n = 0,
        friedman_chisq = NA_real_,
        df = NA_real_,
        raw_friedman_p = NA_real_,
        kendalls_W = NA_real_
      )
    )
  }
  
  f1_matrix <- as.matrix(
    wide[, r9_aligners]
  )
  
  test <- friedman.test(f1_matrix)
  
  tibble(
    paired_n = n,
    friedman_chisq = unname(test$statistic),
    df = unname(test$parameter),
    raw_friedman_p = test$p.value,
    
    # Kendall's W for Friedman:
    # W = chi-square / [n × (k - 1)]
    kendalls_W =
      unname(test$statistic) / (n * (k - 1))
  )
}


r9_friedman <- r9_data %>%
  group_by(Tier, Caller, VCF_Type) %>%
  group_modify(~ run_r9_friedman(.x)) %>%
  ungroup() %>%
  
  # Four omnibus tests per caller:
  # 2 R9 profiles × 2 variant classes
  group_by(Caller) %>%
  mutate(
    bonferroni_friedman_p =
      p.adjust(raw_friedman_p, method = "bonferroni")
  ) %>%
  ungroup() %>%
  
  mutate(
    Tier_label = recode(
      as.character(Tier),
      !!!tier_labels
    ),
    Caller_label = recode(
      as.character(Caller),
      !!!caller_labels
    )
  )


# ================================================================
# 4. R9 DESCRIPTIVE MEDIANS AND MEAN RANKS
# ================================================================

r9_complete <- r9_data %>%
  select(
    Sample,
    Tier,
    Caller,
    VCF_Type,
    Aligner,
    F1
  ) %>%
  distinct() %>%
  pivot_wider(
    names_from = Aligner,
    values_from = F1
  ) %>%
  drop_na(all_of(r9_aligners))


# Rank 1 = highest F1 within each simulated genome.
r9_ranked <- r9_complete %>%
  pivot_longer(
    cols = all_of(r9_aligners),
    names_to = "Aligner",
    values_to = "F1"
  ) %>%
  group_by(
    Tier,
    Caller,
    VCF_Type,
    Sample
  ) %>%
  mutate(
    Rank = rank(
      -F1,
      ties.method = "average"
    )
  ) %>%
  ungroup()


r9_descriptive <- r9_ranked %>%
  group_by(
    Tier,
    Caller,
    VCF_Type,
    Aligner
  ) %>%
  summarise(
    n = n(),
    median_F1 = median(F1),
    q1_F1 = quantile(F1, 0.25),
    q3_F1 = quantile(F1, 0.75),
    mean_F1 = mean(F1),
    sd_F1 = sd(F1),
    mean_rank = mean(Rank),
    .groups = "drop"
  ) %>%
  mutate(
    Tier_label = recode(
      as.character(Tier),
      !!!tier_labels
    ),
    Caller_label = recode(
      as.character(Caller),
      !!!caller_labels
    ),
    Aligner_label = recode(
      Aligner,
      !!!aligner_labels
    )
  )


# ================================================================
# 5. R9 PAIRED WILCOXON POST-HOC TESTS
#
# Bonferroni adjustment is applied to the three pairwise tests
# within each Tier × Caller × VCF_Type stratum.
# ================================================================

r9_pairs <- list(
  c("minimap2_map-ont", "minimap2_lr:hq"),
  c("minimap2_map-ont", "winnowmap"),
  c("minimap2_lr:hq", "winnowmap")
)


run_r9_posthoc <- function(data_subset) {
  
  wide <- data_subset %>%
    select(Sample, Aligner, F1) %>%
    distinct() %>%
    pivot_wider(
      names_from = Aligner,
      values_from = F1
    ) %>%
    drop_na(all_of(r9_aligners))
  
  map_dfr(
    r9_pairs,
    function(pair) {
      
      A <- pair[1]
      B <- pair[2]
      
      result <- paired_wilcox(
        wide[[A]],
        wide[[B]]
      )
      
      result %>%
        mutate(
          condition_A = A,
          condition_B = B
        )
    }
  ) %>%
    mutate(
      bonferroni_p =
        p.adjust(raw_p, method = "bonferroni"),
      
      condition_A_label = recode(
        condition_A,
        !!!aligner_labels
      ),
      
      condition_B_label = recode(
        condition_B,
        !!!aligner_labels
      ),
      
      interpretation = map_chr(
        seq_len(n()),
        ~ assign_direction(
          adjusted_p = bonferroni_p[.x],
          median_delta = median_delta[.x],
          mean_delta = mean_delta[.x],
          label_A = condition_A_label[.x],
          label_B = condition_B_label[.x]
        )
      )
    )
}


r9_posthoc <- r9_data %>%
  group_by(
    Tier,
    Caller,
    VCF_Type
  ) %>%
  group_modify(~ run_r9_posthoc(.x)) %>%
  ungroup() %>%
  mutate(
    Tier_label = recode(
      as.character(Tier),
      !!!tier_labels
    ),
    Caller_label = recode(
      as.character(Caller),
      !!!caller_labels
    )
  )


# View R9 results
r9_friedman %>%
  select(
    Tier_label,
    Caller_label,
    VCF_Type,
    paired_n,
    friedman_chisq,
    kendalls_W,
    raw_friedman_p,
    bonferroni_friedman_p
  ) %>%
  print(n = Inf)


r9_posthoc %>%
  select(
    Tier_label,
    Caller_label,
    VCF_Type,
    condition_A_label,
    condition_B_label,
    n,
    median_delta,
    wilcoxon_W,
    raw_p,
    bonferroni_p,
    interpretation
  ) %>%
  print(n = Inf)


# ================================================================
# 6. R10 PAIRED WILCOXON TESTS
#
# Compare:
#   Minimap2 lr:hq versus Winnowmap
#
# Separate tests for:
#   3 R10 profiles × 2 variant classes
# ================================================================

r10_data <- dat %>%
  filter(
    Tier %in% c(
      "R10_simplex",
      "R10_duplex",
      "R10_mixed"
    ),
    Caller %in% analysis_callers,
    Aligner %in% c(
      "minimap2_lr:hq",
      "winnowmap"
    )
  )


run_r10_wilcox <- function(data_subset) {
  
  wide <- data_subset %>%
    select(Sample, Aligner, F1) %>%
    distinct() %>%
    pivot_wider(
      names_from = Aligner,
      values_from = F1
    ) %>%
    drop_na(
      `minimap2_lr:hq`,
      winnowmap
    )
  
  paired_wilcox(
    wide[["minimap2_lr:hq"]],
    wide[["winnowmap"]]
  )
}


r10_results <- r10_data %>%
  group_by(
    Tier,
    Caller,
    VCF_Type
  ) %>%
  group_modify(~ run_r10_wilcox(.x)) %>%
  ungroup() %>%
  mutate(
    Tier_label = recode(
      as.character(Tier),
      !!!tier_labels
    ),
    Caller_label = recode(
      as.character(Caller),
      !!!caller_labels
    ),
    
    interpretation = map_chr(
      seq_len(n()),
      ~ assign_direction(
        adjusted_p = raw_p[.x],
        median_delta = median_delta[.x],
        mean_delta = mean_delta[.x],
        label_A = "Minimap2 lr:hq",
        label_B = "Winnowmap"
      )
    )
  )


# View R10 results
r10_results %>%
  select(
    Tier_label,
    Caller_label,
    VCF_Type,
    n,
    median_A,
    median_B,
    median_delta,
    mean_delta,
    wilcoxon_W,
    raw_p,
    interpretation
  ) %>%
  print(n = Inf)


# ================================================================
# 7. R10 DELTA-F1 FOREST PLOT
#
# Delta = F1(lr:hq) - F1(Winnowmap)
#
# Positive values favor Minimap2 lr:hq.
# Negative values favor Winnowmap.
#
# Point = median paired delta
# Horizontal line = IQR of paired deltas
# Filled point = Bonferroni-adjusted p < 0.05
# ================================================================

r10_plot_data <- r10_results %>%
  mutate(
    caller_plot_order = factor(
      as.character(Caller),
      levels = c(
        "Clair3_R10_bac",
        "Clair3_R10",
        "Clair3_R9",
        "deepvariant"
      )
    ),

    profile_plot_order = factor(
      as.character(Tier),
      levels = c(
        "R10_simplex",
        "R10_mixed",
        "R10_duplex"
      )
    ),

    delta_percentage_points =
      median_delta * 100,

    q1_percentage_points =
      q1_delta * 100,

    q3_percentage_points =
      q3_delta * 100,

    significance = if_else(
      raw_p < 0.05,
      "p < 0.05",
      "Not significant"
    ),

    plot_label = paste(
      Caller_label,
      Tier_label,
      sep = " | "
    )
  ) %>%
  arrange(
    caller_plot_order,
    profile_plot_order
  ) %>%
  mutate(
    plot_label = factor(
      plot_label,
      levels = rev(unique(plot_label))
    )
  )


r10_delta_plot <- ggplot(
  r10_plot_data,
  aes(
    x = delta_percentage_points,
    y = plot_label
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_errorbarh(
    aes(
      xmin = q1_percentage_points,
      xmax = q3_percentage_points
    ),
    height = 0,
    linewidth = 0.8
  ) +
  geom_point(
    aes(
      shape = significance,
      fill = significance
    ),
    size = 3
  ) +
  facet_wrap(
    ~ VCF_Type,
    scales = "free_x",
    ncol = 1
  ) +
  scale_shape_manual(
    values = c(
      "p < 0.05" = 21,
      "Not significant" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "p < 0.05" = "black",
      "Not significant" = "white"
    )
  ) +
  labs(
    title = "R10 alignment performance: Minimap2 lr:hq versus Winnowmap",
    subtitle = "Paired differences across simulated genomes",
    x = "Median paired ΔF1, percentage points\nPositive values favor Minimap2 lr:hq",
    y = NULL,
    shape = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )


print(r10_delta_plot)

ggsave(
  filename = "R10_lr-hq_vs_Winnowmap_delta_plot.png",
  plot = r10_delta_plot,
  width = 10,
  height = 9,
  dpi = 300
)


# ================================================================
# 8. R9 PROFILE-MATCHED MINIMAP2 VERSUS WINNOWMAP DELTA PLOT
#
# For Guppy HAC:
#   Minimap2 map-ont versus Winnowmap
#
# For Albacore:
#   Minimap2 lr:hq versus Winnowmap
#
# This is the most relevant plot for the practical pipeline decision.
# ================================================================

r9_profile_matched <- bind_rows(

  r9_posthoc %>%
    filter(
      Tier == "R9_hac",
      condition_A == "minimap2_map-ont",
      condition_B == "winnowmap"
    ) %>%
    mutate(
      Minimap2_preset = "map-ont"
    ),

  r9_posthoc %>%
    filter(
      Tier == "R9_fast",
      condition_A == "minimap2_lr:hq",
      condition_B == "winnowmap"
    ) %>%
    mutate(
      Minimap2_preset = "lr:hq"
    )
) %>%
  mutate(
    caller_plot_order = factor(
      as.character(Caller),
      levels = c(
        "Clair3_R10_bac",
        "Clair3_R10",
        "Clair3_R9",
        "deepvariant"
      )
    ),

    mapper_plot_order = factor(
      Minimap2_preset,
      levels = c(
        "map-ont",
        "lr:hq"
      )
    ),

    delta_percentage_points =
      median_delta * 100,

    q1_percentage_points =
      q1_delta * 100,

    q3_percentage_points =
      q3_delta * 100,

    significance = if_else(
      bonferroni_p < 0.05,
      "Bonferroni-adjusted p < 0.05",
      "Not significant"
    ),

    plot_label = paste(
      Caller_label,
      Minimap2_preset,
      Tier_label,
      sep = " | "
    )
  ) %>%
  arrange(
    caller_plot_order,
    mapper_plot_order
  ) %>%
  mutate(
    plot_label = factor(
      plot_label,
      levels = rev(unique(plot_label))
    )
  )


r9_delta_plot <- ggplot(
  r9_profile_matched,
  aes(
    x = delta_percentage_points,
    y = plot_label
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_errorbarh(
    aes(
      xmin = q1_percentage_points,
      xmax = q3_percentage_points
    ),
    height = 0,
    linewidth = 0.8
  ) +
  geom_point(
    aes(
      shape = significance,
      fill = significance
    ),
    size = 3
  ) +
  facet_wrap(
    ~ VCF_Type,
    scales = "free_x",
    ncol = 1
  ) +
  scale_shape_manual(
    values = c(
      "Bonferroni-adjusted p < 0.05" = 21,
      "Not significant" = 21
    )
  ) +
  scale_fill_manual(
    values = c(
      "Bonferroni-adjusted p < 0.05" = "black",
      "Not significant" = "white"
    )
  ) +
  labs(
    title = "R9 profile-matched Minimap2 versus Winnowmap",
    subtitle = paste(
      "Guppy HAC: map-ont;",
      "Albacore: lr:hq;",
      "Threshold = NONE"
    ),
    x = "Median paired ΔF1, percentage points\nPositive values favor Minimap2",
    y = NULL,
    shape = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )


print(r9_delta_plot)

ggsave(
  filename = "R9_profile_matched_Minimap2_vs_Winnowmap_delta_plot.png",
  plot = r9_delta_plot,
  width = 10,
  height = 8,
  dpi = 300
)


# ================================================================
# 9. OPTIONAL: PLOT ALL THREE R9 PAIRWISE CONTRASTS
# ================================================================

r9_all_delta_plot_data <- r9_posthoc %>%
  mutate(
    comparison = paste0(
      str_remove(condition_A_label, "^Minimap2 "),
      " − ",
      str_remove(condition_B_label, "^Minimap2 ")
    ),
    
    delta_percentage_points =
      median_delta * 100,
    
    q1_percentage_points =
      q1_delta * 100,
    
    q3_percentage_points =
      q3_delta * 100,
    
    significance = if_else(
      bonferroni_p < 0.05,
      "Bonferroni-adjusted p < 0.05",
      "Not significant"
    ),
    
    plot_label = paste(
      Tier_label,
      Caller_label,
      comparison,
      sep = " | "
    )
  )


r9_all_delta_plot <- ggplot(
  r9_all_delta_plot_data,
  aes(
    x = delta_percentage_points,
    y = reorder(
      plot_label,
      delta_percentage_points
    )
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_errorbarh(
    aes(
      xmin = q1_percentage_points,
      xmax = q3_percentage_points
    ),
    height = 0,
    linewidth = 0.7
  ) +
  geom_point(
    aes(
      fill = significance
    ),
    shape = 21,
    size = 2.8
  ) +
  facet_wrap(
    ~ VCF_Type,
    scales = "free_x",
    ncol = 1
  ) +
  scale_fill_manual(
    values = c(
      "Bonferroni-adjusted p < 0.05" = "black",
      "Not significant" = "white"
    )
  ) +
  labs(
    title = "R9 paired aligner contrasts",
    x = "Median paired ΔF1, percentage points\nPositive values favor the first aligner listed",
    y = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )


ggsave(
  filename = "R9_all_pairwise_delta_plot.png",
  plot = r9_all_delta_plot,
  width = 12,
  height = 14,
  dpi = 300
)


# ================================================================
# 10. EXPORT STATISTICAL RESULTS
# ================================================================

write.csv(
  r9_friedman,
  "R9_friedman_results_NONE.csv",
  row.names = FALSE
)

write.csv(
  r9_posthoc,
  "R9_wilcoxon_posthoc_NONE.csv",
  row.names = FALSE
)

write.csv(
  r9_descriptive,
  "R9_descriptive_statistics_NONE.csv",
  row.names = FALSE
)

write.csv(
  r10_results,
  "R10_wilcoxon_results_NONE.csv",
  row.names = FALSE
)

write_xlsx(
  list(
    R9_Friedman = r9_friedman,
    R9_Posthoc_Wilcoxon = r9_posthoc,
    R9_Descriptive = r9_descriptive,
    R10_Wilcoxon = r10_results,
    R9_Profile_Matched_Deltas = r9_profile_matched,
    R10_Deltas = r10_plot_data
  ),
  path = "DviONT_statistical_results.xlsx"
)


# ================================================================
# 11. SESSION INFORMATION FOR REPRODUCIBILITY
# ================================================================

capture.output(
  sessionInfo(),
  file = "R_sessionInfo.txt"
)
