# ================================================================
# DviONT F1 score plots stratified by ANI bin
#
# Input:
#   all_callers_aligners_results.xlsx
#
# Output:
#   Four Threshold = NONE F1 plots:
#     - ANI 100
#     - ANI 99.5
#     - ANI 98.5
#     - ANI 97
#
# Final alignment configuration:
#   - R9 fast and R9 hac: Minimap2 map-ont
#   - R10 simplex, mixed, and duplex: Minimap2 lr:hq
#   - Medaka: medaka_minimap2
#
# Each plot contains SNP and INDEL panels and preserves the caller
# and read-profile names used in the pooled main figure.
# ================================================================

# Install once if needed:
# install.packages(c(
#   "tidyverse", "readxl", "paletteer", "scales"
# ))

library(tidyverse)
library(readxl)
library(paletteer)
library(scales)


# ================================================================
# 1. CUSTOM HYBRID F1 TRANSFORM
# ================================================================

f1_logzoom <- trans_new(
  name = "f1_logzoom",

  transform = function(x) {
    x <- pmin(x, 0.999999)

    ifelse(
      x <= 0.9,
      x / 0.9 * 0.5,
      0.5 + (-log10(1 - x)) / 5
    )
  },

  inverse = function(y) {
    ifelse(
      y <= 0.5,
      y * 0.9 / 0.5,
      1 - 10^(-(y - 0.5) * 5)
    )
  },

  breaks = c(
    0,
    0.25,
    0.50,
    0.75,
    0.90,
    0.99,
    0.999,
    0.9999,
    1.0
  ),

  format = percent_format(
    accuracy = 0.01
  )
)


# ================================================================
# 2. LOAD DATA
# ================================================================

input_file <- "all_callers_aligners_results.xlsx"

df <- read_excel(input_file) %>%
  mutate(
    F1 = as.numeric(F1),
    ANI = as.numeric(ANI)
  )


# ================================================================
# 3. ASSIGN THE FOUR TARGET ANI BINS
#
# The workbook contains exact ANI values. The original simulation
# design contains 10 unique genomes in each target bin.
#
# Exact ANI ranges:
#   ANI 100:  ANI >= 99.90
#   ANI 99.5: 99.00 <= ANI < 99.90
#   ANI 98.5: 98.00 <= ANI < 99.00
#   ANI 97:   ANI < 98.00
# ================================================================

df <- df %>%
  mutate(
    ANI_bin = case_when(
      ANI >= 99.90 ~ "ANI 100",
      ANI >= 99.00 ~ "ANI 99.5",
      ANI >= 98.00 ~ "ANI 98.5",
      ANI <  98.00 ~ "ANI 97",
      TRUE ~ NA_character_
    ),

    ANI_bin = factor(
      ANI_bin,
      levels = c(
        "ANI 100",
        "ANI 99.5",
        "ANI 98.5",
        "ANI 97"
      )
    )
  )


# ================================================================
# 4. KEEP THE FINAL ALIGNER CONFIGURATION
# ================================================================

df_selected <- df %>%
  filter(
    Threshold == "NONE",
    (
      Caller != "medaka" &
        Tier %in% c(
          "R9_fast",
          "R9_hac"
        ) &
        Aligner == "minimap2_map-ont"
    ) |
      (
        Caller != "medaka" &
          Tier %in% c(
            "R10_simplex",
            "R10_mixed",
            "R10_duplex"
          ) &
          Aligner == "minimap2_lr:hq"
      ) |
      (
        Caller == "medaka" &
          Aligner == "medaka_minimap2"
      )
  )


# ================================================================
# 5. DISPLAY LABELS AND ORDER
# ================================================================

df_selected <- df_selected %>%
  mutate(
    Caller = recode(
      Caller,
      Clair3_R10_bac = "Clair3-R10-bacteria",
      Clair3_R10 = "Clair3-R10",
      Clair3_R9 = "Clair3-R9",
      deepvariant = "DeepVariant",
      medaka = "Medaka"
    ),

    Read_profile = recode(
      Tier,
      R9_fast = "R9 fast",
      R9_hac = "R9 hac",
      R10_simplex = "R10 simplex",
      R10_mixed = "R10 mixed",
      R10_duplex = "R10 duplex"
    ),

    Caller = factor(
      Caller,
      levels = c(
        "Clair3-R10-bacteria",
        "Clair3-R10",
        "Clair3-R9",
        "DeepVariant",
        "Medaka"
      )
    ),

    Read_profile = factor(
      Read_profile,
      levels = c(
        "R9 fast",
        "R9 hac",
        "R10 simplex",
        "R10 mixed",
        "R10 duplex"
      )
    ),

    VCF_Type = factor(
      VCF_Type,
      levels = c(
        "SNP",
        "INDEL"
      )
    )
  )


# ================================================================
# 6. SANITY CHECKS
# ================================================================

cat("\nUnique simulated genomes per ANI bin:\n")
print(
  df_selected %>%
    distinct(
      ANI_bin,
      Sample,
      ANI
    ) %>%
    count(
      ANI_bin,
      name = "n_unique_genomes"
    ),
  n = Inf
)

cat("\nExact ANI range within each assigned bin:\n")
print(
  df_selected %>%
    distinct(
      ANI_bin,
      Sample,
      ANI
    ) %>%
    group_by(ANI_bin) %>%
    summarise(
      n = n(),
      minimum_exact_ANI = min(ANI),
      maximum_exact_ANI = max(ANI),
      .groups = "drop"
    ),
  n = Inf
)

cat("\nPlotting rows per ANI bin × caller × profile × variant class:\n")
print(
  df_selected %>%
    count(
      ANI_bin,
      Caller,
      Read_profile,
      VCF_Type
    ) %>%
    arrange(
      ANI_bin,
      Caller,
      Read_profile,
      VCF_Type
    ),
  n = Inf
)


# ================================================================
# 7. PLOTTING FUNCTION
#
# The plot is intentionally kept clean:
#   - no title
#   - no subtitle
#   - no methodological annotation inside the panel
#
# ANI-bin information should be stated in the figure caption or
# supplementary figure label.
# ================================================================

make_f1_plot <- function(
    data,
    filename
) {

  p <- ggplot(
    data,
    aes(
      x = Caller,
      y = F1,
      color = Read_profile
    )
  ) +

    geom_boxplot(
      position = position_dodge(
        width = 0.82
      ),
      width = 0.72,
      outlier.shape = NA,
      alpha = 0.35,
      linewidth = 0.55
    ) +

    geom_point(
      position = position_jitterdodge(
        jitter.width = 0.18,
        dodge.width = 0.82
      ),
      shape = 21,
      fill = "white",
      stroke = 0.55,
      size = 1.15,
      alpha = 0.72
    ) +

    facet_wrap(
      ~ VCF_Type,
      nrow = 1
    ) +

    scale_colour_paletteer_d(
      "palettetown::salamence",
      name = "Read profile"
    ) +

    scale_y_continuous(
      trans = f1_logzoom,
      limits = c(
        0,
        1.001
      ),
      expand = expansion(
        mult = c(
          0.01,
          0.02
        )
      )
    ) +

    labs(
      x = "Variant caller",
      y = "F1 score"
    ) +

    theme_bw(
      base_size = 13
    ) +

    theme(
      axis.text.x = element_text(
        angle = 38,
        hjust = 1,
        vjust = 1
      ),

      axis.title = element_text(
        face = "bold"
      ),

      strip.text = element_text(
        face = "bold",
        size = 13
      ),

      panel.grid.minor = element_blank(),

      panel.grid.major.x = element_blank(),

      legend.position = "right",

      legend.title = element_text(
        face = "bold"
      ),

      legend.key.height = grid::unit(
        0.65,
        "cm"
      ),

      plot.margin = margin(
        10,
        14,
        10,
        10
      )
    )

  ggsave(
    filename = filename,
    plot = p,
    width = 12,
    height = 6,
    dpi = 300
  )

  ggsave(
    filename = sub(
      "\\.png$",
      ".pdf",
      filename
    ),
    plot = p,
    width = 12,
    height = 6
  )

  print(p)
}


# ================================================================
# 8. GENERATE FOUR ANI-STRATIFIED PLOTS
# ================================================================

ani_output_names <- c(
  "ANI 100"  = "ANI100",
  "ANI 99.5" = "ANI99.5",
  "ANI 98.5" = "ANI98.5",
  "ANI 97"   = "ANI97"
)

walk(
  levels(df_selected$ANI_bin),
  function(current_bin) {

    current_data <- df_selected %>%
      filter(
        ANI_bin == current_bin
      )

    output_stub <- unname(
      ani_output_names[current_bin]
    )

    make_f1_plot(
      data = current_data,
      filename = paste0(
        "F1_scores_",
        output_stub,
        "_NONE_selected_aligners.png"
      )
    )

    write_csv(
      current_data,
      paste0(
        "F1_scores_",
        output_stub,
        "_NONE_selected_aligners_data.csv"
      )
    )
  }
)


# ================================================================
# 9. EXPORT A COMBINED DATA FILE USED FOR ALL FOUR PLOTS
# ================================================================

write_csv(
  df_selected,
  "F1_scores_by_ANI_NONE_selected_aligners_all_plot_data.csv"
)


# ================================================================
# 10. SAVE SESSION INFORMATION
# ================================================================

capture.output(
  sessionInfo(),
  file = "R_sessionInfo_F1_plots_by_ANI.txt"
)
