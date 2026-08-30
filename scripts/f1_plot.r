# F1 plot
library(tidyverse)
library(readxl)
library(paletteer)
library(scales)

# ==========================
# Custom hybrid transform (safe for 100%)
# ==========================
f1_logzoom <- trans_new(
  name = "f1_logzoom",
  transform = function(x) {
    x <- pmin(x, 0.999999)   # clamp so it never reaches 1
    ifelse(x <= 0.9, x/0.9*0.5, 0.5 + (-log10(1-x))/5)
  },
  inverse = function(y) {
    ifelse(y <= 0.5, y*0.9/0.5, 1 - 10^(-(y-0.5)*5))
  },
  breaks = c(0,0.25,0.5,0.75,0.90,0.99,0.999,0.9999,1.0),
  format = percent_format(accuracy = 0.01)
)

# ==========================
# Load and clean data
# ==========================
df <- read_excel("evaluation_summary_allcallers_vcfdist.xlsx",
                 sheet = "evaluation_summary_allcallers") %>%
    mutate(
        F1 = as.numeric(F1),  # ensure numeric
        Caller = case_when(
            str_detect(Caller, "dviont_results_v430")   ~ "clair3-bac",
            str_detect(Caller, "dviont_results_v500")   ~ "clair3-v500",
            str_detect(Caller, "dviont_results_g5014")  ~ "clair3-legacy",
            str_detect(Caller, "clair3")                ~ "clair3-legacy",
            str_detect(Caller, "deepvariant")           ~ "deepvariant",
            str_detect(Caller, "medaka")                ~ "medaka",
            TRUE ~ Caller
        ),
        Model = case_when(
            str_detect(Tier, "Albacore")   ~ "fast",
            str_detect(Tier, "Guppy_HAC")  ~ "hac",
            str_detect(Tier, "simplex")    ~ "sup-simplex",
            str_detect(Tier, "mixed")      ~ "sup-mixed",
            str_detect(Tier, "duplex")     ~ "sup-duplex",
            TRUE ~ Tier
        )
    )

df$Caller <- factor(df$Caller,
                    levels = c("clair3-bac","clair3-v500","clair3-legacy",
                               "deepvariant","medaka"))
df$Model <- factor(df$Model,
                   levels = c("fast","hac","sup-simplex","sup-mixed","sup-duplex"))
df$VCF_Type <- factor(df$VCF_Type, levels = c("SNP","INDEL"))

# ==========================
# Split into None vs Threshold-applied
# ==========================
df_none <- df %>% filter(Threshold == "NONE")
df_thresh <- df %>% filter(Threshold != "NONE")

# ==========================
# Plotting function
# ==========================
make_plot <- function(data, filename) {
  p <- ggplot(data, aes(x = Caller, y = F1, color = Model)) +
    geom_boxplot(position = position_dodge(width = 0.8),
                 outlier.shape = NA, alpha = 0.4) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8),
                shape = 21, fill = NA, stroke = 0.6,
                size = 1, alpha = 0.8) +
    facet_wrap(~VCF_Type) +
    scale_colour_paletteer_d("palettetown::salamence") +
    scale_y_continuous(
      trans = f1_logzoom,
      limits = c(0, 1.001)   # allow just above 100% for padding
    ) +
    theme_bw(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right") +
    labs(y = "F1 Score", x = "Variant Caller")
  
  ggsave(filename, p, width = 12, height = 6, dpi = 300)
}

# ==========================
# Make both plots
# ==========================
make_plot(df_none,   "ANI100_F1_scores_logzoom_none_vcfdist.png")
make_plot(df_thresh, "ANI100_F1_scores_logzoom_threshold_vcfdist.png")

# ROC plot with raw sample curves + averaged SEM
library(tidyverse)
library(scales)
library(paletteer)

# ---- Custom log-zoom transform ----
prec_logzoom <- trans_new(
  name = "prec_logzoom",
  transform = function(x) {
    x <- pmin(x, 0.999999)
    ifelse(x <= 0.9, x/0.9*0.5, 0.5 + (-log10(1-x))/5)
  },
  inverse = function(y) {
    ifelse(y <= 0.5, y*0.9/0.5, 1 - 10^(-(y-0.5)*5))
  },
  breaks = c(0,0.25,0.5,0.75,0.90,0.99,0.999,0.9999,1.0),
  format = percent_format(accuracy = 0.01)
)

# ---- Load data ----
df <- read_tsv("rtg_precision_recall_master.tsv")

df <- df %>%
  mutate(Caller = case_when(
    str_detect(Caller, "v430")   ~ "clair3-bac",
    str_detect(Caller, "v500")   ~ "clair3-v500",
    str_detect(Caller, "g5014")  ~ "clair3-legacy",
    str_detect(Caller, "deepvariant") ~ "deepvariant",
    str_detect(Caller, "medaka") ~ "medaka",
    TRUE ~ Caller
  ),
  Model = case_when(
    str_detect(Model, "simplex")    ~ "sup-simplex",
    str_detect(Model, "mixed")      ~ "sup-mixed",
    str_detect(Model, "duplex")     ~ "sup-duplex",
    TRUE ~ Model
  )) %>%
  filter(!is.na(Model))   # drop fast + hac

df$Caller <- factor(df$Caller,
  levels = c("clair3-bac","clair3-v500","clair3-legacy","deepvariant","medaka"))
df$Model <- factor(df$Model,
  levels = c("sup-simplex","sup-mixed","sup-duplex"))
df$VCF_Type <- factor(df$VCF_Type, levels = c("snp","indel"))

# ---- Monotonic clean ----
df_clean <- df %>%
  group_by(Caller, Model, VCF_Type, Sample) %>%
  arrange(desc(Score), .by_group=TRUE) %>%
  mutate(
    Recall = cummax(Recall),
    Precision = cummin(Precision)
  ) %>%
  ungroup()

# ---- Average with recall bins ----
recall_bins <- seq(0, 1, by=0.01)
df_binned <- df_clean %>%
  mutate(Recall_bin = cut(Recall, breaks=recall_bins, include.lowest=TRUE, labels=FALSE)) %>%
  group_by(Caller, Model, VCF_Type, Recall_bin) %>%
  summarise(Recall = mean(Recall, na.rm=TRUE),
            Precision_mean = mean(Precision, na.rm=TRUE),
            Precision_se = sd(Precision, na.rm=TRUE)/sqrt(n()),
            .groups="drop")

df_binned <- df_binned %>% filter(!is.na(Model))

# ---- Plot ----
p <- ggplot() +
  # raw faint curves
  geom_path(data=df_clean,
            aes(x=Recall, y=Precision, group=interaction(Sample,Caller),
                color=Caller, linetype=Caller),
            alpha=0.2, size=0.4) +
  # averaged bold curve
  geom_path(data=df_binned,
            aes(x=Recall, y=Precision_mean, color=Caller, linetype=Caller),
            size=1) +
  geom_ribbon(data=df_binned,
              aes(x=Recall, ymin=Precision_mean-Precision_se,
                  ymax=Precision_mean+Precision_se, fill=Caller),
              alpha=0.1, inherit.aes=FALSE) +
  facet_grid(VCF_Type ~ Model) +
  scale_colour_paletteer_d("wesanderson::Darjeeling1") +
  scale_fill_paletteer_d("wesanderson::Darjeeling1") +
  scale_linetype_manual(values=c("longdash","dashed","dotdash","twodash","dotted")) +
  scale_x_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  scale_y_continuous(trans=prec_logzoom, limits=c(0,1.002)) +
  theme_bw(base_size=15) +
  theme(axis.text.x=element_text(angle=45,hjust=1),
        legend.position="bottom",
        legend.key.width=unit(2,"cm")) +
  labs(x="Recall", y="Precision",
       title="Precision–Recall Curves (Raw curves + Average ± SEM, sup models only)")

ggsave("ANI100_PR_curves_sup_only.png", p, width=14, height=8, dpi=300)

# ROC plot
library(tidyverse)
library(scales)
library(paletteer)

# ---- Custom log-zoom transform ----
prec_logzoom <- trans_new(
  name = "prec_logzoom",
  transform = function(x) {
    x <- pmin(x, 0.999999)
    ifelse(x <= 0.9, x/0.9*0.5, 0.5 + (-log10(1-x))/5)
  },
  inverse = function(y) {
    ifelse(y <= 0.5, y*0.9/0.5, 1 - 10^(-(y-0.5)*5))
  },
  breaks = c(0,0.25,0.5,0.75,0.90,0.99,0.999,0.9999,1.0),
  format = percent_format(accuracy = 0.01)
)

# ---- Load data ----
df <- read_tsv("rtg_precision_recall_master.tsv")

df <- df %>%
  mutate(Caller = case_when(
    str_detect(Caller, "v430")   ~ "clair3-bac",
    str_detect(Caller, "v500")   ~ "clair3-v500",
    str_detect(Caller, "g5014")  ~ "clair3-legacy",
    str_detect(Caller, "deepvariant") ~ "deepvariant",
    str_detect(Caller, "medaka") ~ "medaka",
    TRUE ~ Caller
  ),
  Model = case_when(
    str_detect(Model, "simplex")    ~ "sup-simplex",
    str_detect(Model, "mixed")      ~ "sup-mixed",
    str_detect(Model, "duplex")     ~ "sup-duplex",
    TRUE ~ Model
  )) %>%
  filter(!is.na(Model))   # remove fast + hac

df$Caller <- factor(df$Caller,
  levels = c("clair3-bac","clair3-v500","clair3-legacy","deepvariant","medaka"))
df$Model <- factor(df$Model,
  levels = c("sup-simplex","sup-mixed","sup-duplex"))
df$VCF_Type <- factor(df$VCF_Type, levels = c("snp","indel"))

# ---- Interpolation ----
interp_pr <- function(d, recall_grid) {
  approx(x = d$Recall, y = d$Precision, xout = recall_grid,
         rule = 2, ties = "ordered")$y
}

recall_grid <- seq(0, 1, by = 0.01)

df_interp <- df %>%
  group_by(Caller, Model, VCF_Type, Sample) %>%
  summarise(Precision_interp = list(interp_pr(cur_data(), recall_grid)),
            .groups="drop") %>%
  unnest_wider(Precision_interp, names_sep="_") %>%
  pivot_longer(starts_with("Precision_interp"),
               names_to="grid", values_to="Precision") %>%
  mutate(Recall = recall_grid[as.integer(str_extract(grid, "\\d+"))])

df_avg <- df_interp %>%
  group_by(Caller, Model, VCF_Type, Recall) %>%
  summarise(Precision_mean = mean(Precision, na.rm=TRUE),
            Precision_se = sd(Precision, na.rm=TRUE)/sqrt(n()),
            .groups="drop")

df_avg <- df_avg %>% filter(!is.na(Model))

# ---- Plot ----
p <- ggplot(df_avg, aes(x=Recall, y=Precision_mean,
                        color=Caller, linetype=Caller)) +
  geom_path(size=0.8) +   # thicker lines
  geom_ribbon(aes(ymin=Precision_mean-Precision_se,
                  ymax=Precision_mean+Precision_se,
                  fill=Caller),
              alpha=0.1, color=NA) +
  facet_grid(VCF_Type ~ Model) +
  scale_colour_paletteer_d("wesanderson::Darjeeling1") +
  scale_fill_paletteer_d("wesanderson::Darjeeling1") +
  scale_linetype_manual(values=c("longdash","dashed","dotdash","twodash","dotdash")) +
  scale_x_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  scale_y_continuous(trans=prec_logzoom, limits=c(0,1.002)) +  # allow headroom
  theme_bw(base_size=15) +
  theme(axis.text.x=element_text(angle=45,hjust=1),
        legend.position="bottom",
        legend.key.width=unit(2,"cm")) +
  labs(x="Recall", y="Precision",
       title="Precision–Recall Curves (Average ± SEM, sup models only)")

ggsave("ANI100_PR_curves_sup_only.png", p, width=14, height=8, dpi=300)

# F1 comparison plot: Clair3 full-alignment vs DviONT merged
library(tidyverse)
library(readxl)
library(paletteer)
library(scales)
library(grid)   # for unit()

# ==========================
# Custom hybrid transform (safe for 100%)
# ==========================
f1_logzoom <- trans_new(
    name = "f1_logzoom",
    transform = function(x) {
        x <- pmin(x, 0.999999)   # clamp so it never reaches 1
        ifelse(x <= 0.9, x/0.9*0.5, 0.5 + (-log10(1-x))/5)
    },
    inverse = function(y) {
        ifelse(y <= 0.5, y*0.9/0.5, 1 - 10^(-(y-0.5)*5))
    },
    breaks = c(0,0.25,0.5,0.75,0.90,0.99,0.999,0.9999,1.0),
    format = percent_format(accuracy = 0.01)
)

# ==========================
# Load both datasets
# ==========================
dviont <- read_excel("evaluation_summary_allcallers.xlsx",
                     sheet = "evaluation_summary_allcallers") %>%
    filter(str_detect(Caller, "dviont_results")) %>%
    mutate(Source = "DviONT-merge") %>%
    mutate(across(c(TP, TP_call, FP, FN, Precision, Recall, F1), as.numeric))

clair3 <- read_excel("evaluation_summary_clair3.xlsx",
                     sheet = "evaluation_summary_clair3") %>%
    filter(str_detect(Caller, "dviont_results")) %>%
    mutate(Source = "Clair3-full") %>%
    mutate(across(c(TP, TP_call, FP, FN, Precision, Recall, F1), as.numeric))

# Combine
df <- bind_rows(dviont, clair3)

# ==========================
# Clean caller/model labels
# ==========================
df <- df %>%
    mutate(Caller = case_when(
        str_detect(Caller, "v430")   ~ "clair3-bac",
        str_detect(Caller, "v500")   ~ "clair3-v500",
        str_detect(Caller, "g5014")  ~ "clair3-legacy",
        TRUE ~ Caller
    ),
    Model = case_when(
        str_detect(Tier, "Albacore")   ~ "fast",
        str_detect(Tier, "Guppy_HAC")  ~ "hac",
        str_detect(Tier, "simplex")    ~ "sup-simplex",
        str_detect(Tier, "mixed")      ~ "sup-mixed",
        str_detect(Tier, "duplex")     ~ "sup-duplex",
        TRUE ~ Tier
    ))

df$Caller <- factor(df$Caller,
                    levels = c("clair3-bac","clair3-v500","clair3-legacy"))
df$Model <- factor(df$Model,
                   levels = c("fast","hac","sup-simplex","sup-mixed","sup-duplex"))
df$VCF_Type <- factor(df$VCF_Type, levels = c("snp","indel"))

# ==========================
# Split into None vs Threshold-applied
# ==========================
df_none <- df %>% filter(Threshold == "None")
df_thresh <- df %>% filter(Threshold != "None")

# ==========================
# Plotting function
# ==========================
make_plot <- function(data, filename) {
    p <- ggplot(data, aes(x = Caller, y = F1, color = Source, fill = Source)) +
        geom_boxplot(position = position_dodge(width = 0.7),
                     outlier.shape = NA, alpha = 0.3) +
        geom_jitter(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8),
                    shape = 21, fill = NA, stroke = 0.6,
                    size = 1, alpha = 0.8) +
        facet_grid(VCF_Type ~ Model) +
        scale_colour_paletteer_d("nationalparkcolors::Hawaii") +
        scale_fill_paletteer_d("nationalparkcolors::Hawaii") +
        scale_y_continuous(
            trans = f1_logzoom,
            limits = c(0, 1.001)
        ) +
        theme_bw(base_size = 12) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y = element_text(size = 10),
            strip.text = element_text(size = 10, face = "bold"),
            legend.position = "bottom",
            panel.spacing = unit(1, "lines")
        ) +
        labs(y = "F1 Score", x = "Variant Caller",
             title = "Clair3 full-alignment vs DviONT merge_vcf")
    
    ggsave(filename, p, width = 16, height = 10, dpi = 300)
}

# ==========================
# Make both plots
# ==========================
make_plot(df_none,   "ANI100indels_F1_clair3_vs_dviont_none.png")
make_plot(df_thresh, "ANI100indels_F1_clair3_vs_dviont_threshold.png")

# ============================================================
# Precision–Recall Plot for vcfdist outputs
# ============================================================

library(tidyverse)
library(scales)
library(paletteer)

# ---- Custom log-zoom transform ----
prec_logzoom <- trans_new(
    name = "prec_logzoom",
    transform = function(x) {
        x <- pmin(x, 0.999999)
        ifelse(x <= 0.9, x/0.9*0.5, 0.5 + (-log10(1-x))/5)
    },
    inverse = function(y) {
        ifelse(y <= 0.5, y*0.9/0.5, 1 - 10^(-(y-0.5)*5))
    },
    breaks = c(0,0.25,0.5,0.75,0.90,0.99,0.999,0.9999,1.0),
    format = percent_format(accuracy = 0.01)
)

# ---- Load data ----
df <- read_tsv("vcfdist_precision_recall_master.tsv")

# ---- Label normalization ----
df <- df %>%
    mutate(
        Caller = case_when(
            str_detect(Caller, "v430")   ~ "clair3-bac",
            str_detect(Caller, "v500")   ~ "clair3-v500",
            str_detect(Caller, "g5014")  ~ "clair3-legacy",
            str_detect(Caller, "deepvariant") ~ "deepvariant",
            str_detect(Caller, "medaka") ~ "medaka",
            TRUE ~ Caller
        ),
        Model = case_when(
            str_detect(Model, "simplex") ~ "sup-simplex",
            str_detect(Model, "mixed")   ~ "sup-mixed",
            str_detect(Model, "duplex")  ~ "sup-duplex",
            str_detect(Model, "fast")    ~ "fast",
            str_detect(Model, "hac")     ~ "hac",
            TRUE ~ Model
        )
    ) %>%
    filter(!Model %in% c("fast", "hac", "sup-mixed"))   # drop fast/hac entirely

df$Caller <- factor(df$Caller,
                    levels = c("clair3-bac","clair3-v500","clair3-legacy","deepvariant","medaka"))
df$Model <- factor(df$Model,
                   levels = c("sup-simplex","sup-mixed","sup-duplex"))
df$VCF_Type <- factor(df$VCF_Type, levels = c("snp","indel"))

# ---- Average Precision/Recall across samples and sort by Recall ----
df_avg <- df %>%
  group_by(Caller, Model, VCF_Type, Min_Qual) %>%
  summarise(
    Precision_mean = mean(Precision, na.rm = TRUE),
    Precision_se   = sd(Precision, na.rm = TRUE) / sqrt(n()),
    Recall_mean    = mean(Recall, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Caller, Model, VCF_Type, Recall_mean)

# ---- Plot ----
p <- df_avg %>%
  filter(!is.na(Model)) %>%
  ggplot(aes(x = Recall_mean, y = Precision_mean,
             color = Caller, linetype = Caller)) +
  geom_path(size = 0.8, lineend = "round") +
  geom_ribbon(aes(ymin = Precision_mean - Precision_se,
                  ymax = Precision_mean + Precision_se,
                  fill = Caller),
              alpha = 0.1, color = NA) +
  facet_grid(VCF_Type ~ Model) +
  scale_colour_paletteer_d("wesanderson::Darjeeling1") +
  scale_fill_paletteer_d("wesanderson::Darjeeling1") +
  scale_linetype_manual(values = c("solid","dashed","dotdash","twodash","longdash")) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_y_continuous(trans = prec_logzoom, limits = c(0, 1.002)) +
  theme_bw(base_size = 15) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.key.width = unit(2, "cm")
  ) +
  labs(
    x = "Recall",
    y = "Precision",
    title = "Precision–Recall Curves"
  )

ggsave("ANI97_PR_curves.png", p, width = 14, height = 8, dpi = 300)

cat("✅ Plot saved to ANI97_PR_curves.png\n")

#minimap2 vs winnowmap
library(tidyverse)
library(paletteer)

# ---- input files ----
files <- tribble(
  ~ANI,   ~file,
  "100",  "ani100_corrected_winnowmap_vs_minimap2_by_tier.tsv",
  "99.5", "ani995_corrected_with_deepvariant_winnowmap_vs_minimap2_by_tier.tsv",
  "98.5", "ani985_corrected_with_deepvariant_winnowmap_vs_minimap2_by_tier.tsv",
  "97",   "ani97_corrected_with_deepvariant_winnowmap_vs_minimap2_by_tier.tsv"
)

df_all <- files %>%
  mutate(data = map(file, ~read_tsv(.x, show_col_types = FALSE))) %>%
  unnest(data)

# ---- clean and subset ----
plot_df <- df_all %>%
  filter(
    Metric == "F1",
    Threshold == "BEST",
    str_detect(Tier, "SUP|HAC|Albacore")
  ) %>%
  mutate(
    ANI = factor(ANI, levels = c("100", "99.5", "98.5", "97")),
    Tier = recode(
      Tier,
      "R10_K14_simplex_SUP" = "R10 SUP simplex",
      "R10_K14_mixed_SUP"   = "R10 SUP mixed",
      "R10_K14_duplex_SUP"  = "R10 SUP duplex",
      "R9.4.1_Guppy_HAC"    = "R9 HAC",
      "R9_Albacore"         = "R9 FAST"
    ),
    Tier = factor(
      Tier,
      levels = c("R10 SUP simplex", "R10 SUP mixed", "R10 SUP duplex", "R9 HAC", "R9 FAST")
    ),
    Caller = recode(
      Caller,
      "clair3_bacteria_v430" = "Clair3 bacteria",
      "clair3_v500" = "Clair3 v500",
      "clair3_g5014_legacy" = "Clair3 legacy",
      "deepvariant" = "DeepVariant"
    ),
    Caller = factor(
      Caller,
      levels = c(
        "Clair3 bacteria",
        "Clair3 v500",
        "Clair3 legacy",
        "DeepVariant"
      )
    )
  ) %>%
  filter(!is.na(Caller)) %>%   # <- this removes the NA facet/column
  mutate(
    VCF_Type = factor(VCF_Type, levels = c("SNP", "INDEL")),
    delta_label = sprintf("%.4f", Mean_delta),
    sig_label = case_when(
      BH_q < 0.05 & Mean_delta > 0 ~ "*",
      BH_q < 0.05 & Mean_delta < 0 ~ "†",
      TRUE ~ ""
    ),
    tile_label = paste0(delta_label, sig_label)
  )

low_col  <- "purple3"
mid_col <- "#ECECEC"
high_col <- "lightpink2"

# ---- plot ----
p_sup_heatmap <- ggplot(
  plot_df,
  aes(
    x = ANI,
    y = Tier,
    fill = Mean_delta
  )
) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(
    aes(label = tile_label),
    size = 3.2,
    fontface = "bold"
  ) +
  facet_grid(
    VCF_Type ~ Caller,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_gradient2(
    low = low_col,
    mid = mid_col,
    high = high_col,
    midpoint = 0,
    limits = c(-0.01, 0.01),
    oob = scales::squish,
    name = expression(Delta*"F1")
  ) +
  labs(
    title = "Threshold-optimized mapper effects across ANI groups and read profiles",
    subtitle = "ΔF1 = winnowmap − minimap2",
    x = "ANI group",
    y = "Read profile",
    caption = "* significant improvement after BH correction; † significant decrease after BH correction"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.caption = element_text(size = 9, color = "gray30")
  )

p_sup_heatmap

ggsave(
  "all_decision_heatmap_BEST_F1.png",
  p_sup_heatmap,
  width = 12,
  height = 6.5,
  dpi = 800
)

# ---- caller-separated decision summary ----
decision_by_caller <- df_all %>%
  filter(
    Metric == "F1",
    Threshold == "NONE"
  ) %>%
  mutate(
    group = case_when(
      str_detect(Tier, "SUP") ~ "R10 SUP",
      str_detect(Tier, "HAC") ~ "R9 HAC",
      str_detect(Tier, "Albacore") ~ "R9 FAST",
      TRUE ~ Tier
    ),
    group = factor(group, levels = c("R10 SUP", "R9 HAC", "R9 FAST")),
    Caller = recode(
      Caller,
      "clair3_bacteria_v430" = "Clair3 bacteria",
      "clair3_v500" = "Clair3 v500",
      "clair3_g5014_legacy" = "Clair3 legacy",
      "deepvariant" = "DeepVariant"
    ),
    Caller = factor(
      Caller,
      levels = c(
        "DeepVariant",        
        "Clair3 legacy",
        "Clair3 v500",
        "Clair3 bacteria"
      )
    ),
    VCF_Type = factor(VCF_Type, levels = c("SNP", "INDEL"))
  ) %>%
  group_by(Caller, group, VCF_Type) %>%
  summarise(
    n_tests = n(),
    n_sig_improve = sum(BH_q < 0.05 & Mean_delta > 0, na.rm = TRUE),
    n_sig_decrease = sum(BH_q < 0.05 & Mean_delta < 0, na.rm = TRUE),
    median_delta = median(Mean_delta, na.rm = TRUE),
    mean_delta = mean(Mean_delta, na.rm = TRUE),
    max_delta = max(Mean_delta, na.rm = TRUE),
    min_delta = min(Mean_delta, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    sig_balance = n_sig_improve - n_sig_decrease,
    label = paste0(
      "+", n_sig_improve,
      " / -", n_sig_decrease,
      "\nmed Δ=", sprintf("%.4f", median_delta)
    )
  )

write_tsv(decision_by_caller, "mapper_decision_summary_by_caller_NONE_F1.tsv")

#tile plot?
low_col  <- "purple3"
mid_col <- "#ECECEC"
high_col <- "lightpink2"

p_decision_counts <- ggplot(
  decision_by_caller,
  aes(
    x = group,
    y = Caller,
    fill = sig_balance
  )
) +
  geom_tile(color = "#F2F0EE", linewidth = 0.7) +
  geom_text(
    aes(label = label),
    size = 3.2,
    fontface = "bold",
    color = "#222222"
  ) +
  facet_wrap(~VCF_Type, ncol = 1) +
  scale_fill_gradient2(
    low = low_col,
    mid = mid_col,
    high = high_col,
    midpoint = 0,
    name = "Significant\nbalance\n(+ improve - decrease)"
  ) +
  labs(
    title = "Significant mapper effects are concentrated in HAC INDELs",
    subtitle = "Cell text shows significant improvements/decreases and median ΔF1; ΔF1 = winnowmap − minimap2",
    x = "Read profile group",
    y = "Caller",
    caption = "Significance: paired Wilcoxon signed-rank test with BH correction. Effect size shown as median ΔF1."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 12),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.caption = element_text(size = 9, color = "gray30")
  )

p_decision_counts

ggsave(
  "mapper_decision_summary_by_caller_counts_NONE_F1.png",
  p_decision_counts,
  width = 10,
  height = 7,
  dpi = 800
)