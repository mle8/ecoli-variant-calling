# ================================================================
# DviONT F1 score plots across all ANI levels
#
# Input:
#   all_callers_aligners_results.xlsx
#
# Selected alignment configuration:
#   R9 fast and R9 hac:
#     - map-ont for Clair3 and DeepVariant
#   R10 simplex, mixed, and duplex:
#     - lr:hq for Clair3 and DeepVariant
#   Medaka:
#     - medaka_minimap2
#
# All ANI levels are pooled.
# Separate plots are generated for Threshold = NONE and BEST.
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

input_file <- "../results/evaluation/all_callers_aligners_results.xlsx"

df <- read_excel(input_file) %>%
  mutate(
    F1 = as.numeric(F1)
  )


# ================================================================
# 3. KEEP THE FINAL ALIGNER CONFIGURATION
#
# R9:
#   map-ont for Clair3 and DeepVariant
#
# R10:
#   lr:hq for Clair3 and DeepVariant
#
# Medaka:
#   medaka_minimap2
# ================================================================

df_selected <- df %>%
  filter(
    (
      Caller != "medaka" &
        Tier %in% c("R9_fast", "R9_hac") &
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
# 4. DISPLAY LABELS AND ORDER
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
# 5. SANITY CHECKS
# ================================================================

cat("\nSelected row counts:\n")
print(
  df_selected %>%
    count(
      Threshold,
      Caller,
      Read_profile,
      VCF_Type
    ) %>%
    arrange(
      Threshold,
      Caller,
      Read_profile,
      VCF_Type
    ),
  n = Inf
)

cat("\nSelected aligners by caller and profile:\n")
print(
  df_selected %>%
    distinct(
      Caller,
      Read_profile,
      Aligner
    ) %>%
    arrange(
      Caller,
      Read_profile
    ),
  n = Inf
)


# ================================================================
# 6. SPLIT NONE AND BEST THRESHOLD DATA
# ================================================================

df_none <- df_selected %>%
  filter(Threshold == "NONE")

df_best <- df_selected %>%
  filter(Threshold == "BEST")


# ================================================================
# 7. PLOTTING FUNCTION
# ================================================================

make_f1_plot <- function(
    data,
    filename,
    legend_title = "Read profile"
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
      name = legend_title
    ) +

    scale_y_continuous(
      trans = f1_logzoom,
      limits = c(0, 1.001),
      expand = expansion(
        mult = c(0.01, 0.02)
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
# 8. GENERATE PLOTS
# ================================================================

make_f1_plot(
  data = df_none,
  filename = "F1_scores_all_ANI_NONE_selected_aligners.png"
)

make_f1_plot(
  data = df_best,
  filename = "F1_scores_all_ANI_BEST_selected_aligners.png"
)


# ================================================================
# 9. EXPORT THE EXACT DATA USED FOR EACH PLOT
# ================================================================

write_csv(
  df_none,
  "F1_scores_all_ANI_NONE_selected_aligners_data.csv"
)

write_csv(
  df_best,
  "F1_scores_all_ANI_BEST_selected_aligners_data.csv"
)


# ================================================================
# 10. SAVE SESSION INFORMATION
# ================================================================

capture.output(
  sessionInfo(),
  file = "R_sessionInfo_F1_plots.txt"
)
