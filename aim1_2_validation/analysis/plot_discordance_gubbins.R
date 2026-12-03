#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# Edit paths if needed. Lifted mask files are produced by project_gubbins_mask.py.
pairs <- list(
  MB10129_MB16388 = list(
    label = "MB10129/MB16388",
    reference = "MB10129",
    genome_length = 4985966,
    discordant = "MB10129_MB16388/discordant_positions.tsv",
    mask = "MB10129_MB16388/gubbins/MB10129_MB16388_lifted_gubbins_mask_intervals_pair_reference.tsv"
  ),
  MB17374_MB18413 = list(
    label = "MB17374/MB18413",
    reference = "MB17374",
    genome_length = 5128120,
    discordant = "MB17374_MB18413/discordant_positions.tsv",
    mask = "MB17374_MB18413/gubbins/MB17374_MB18413_lifted_gubbins_mask_intervals_pair_reference.tsv"
  )
)

out_png <- "Aim1_2_discordant_SNPs_lifted_Gubbins_mask.png"
out_pdf <- "Aim1_2_discordant_SNPs_lifted_Gubbins_mask.pdf"

make_plot <- function(info) {
  snps <- read.delim(info$discordant, check.names = FALSE)
  mask <- read.delim(info$mask, check.names = FALSE)

  dv <- snps %>% filter(CATEGORY == "dviont_only")
  sn <- snps %>% filter(CATEGORY == "snippy_only")
  da <- snps %>% filter(CATEGORY == "same_position_different_allele")

  ggplot() +
    geom_rect(
      aes(xmin = 1, xmax = info$genome_length, ymin = 0, ymax = 1),
      fill = "grey85", color = "black", linewidth = 0.45
    ) +
    geom_rect(
      data = mask,
      aes(xmin = start, xmax = end, ymin = 0, ymax = 1),
      fill = "seagreen4", alpha = 0.30, color = NA
    ) +
    geom_segment(
      data = dv,
      aes(x = POS, xend = POS, y = 0.65, yend = 0.95),
      color = "darkorange2", linewidth = 0.6
    ) +
    geom_segment(
      data = sn,
      aes(x = POS, xend = POS, y = 0.35, yend = 0.60),
      color = "steelblue3", linewidth = 0.7
    ) +
    geom_point(
      data = da,
      aes(x = POS, y = 0.18),
      shape = 21, size = 2.3, fill = "grey35", color = "black"
    ) +
    annotate(
      "text", x = info$genome_length * 0.005, y = 1.35,
      hjust = 0, fontface = "bold",
      label = paste0(info$label, "  (reference: ", info$reference, ")")
    ) +
    annotate(
      "text", x = info$genome_length * 0.995, y = 1.35,
      hjust = 1,
      label = paste0(
        "DviONT-only: ", nrow(dv),
        "   Snippy-only: ", nrow(sn),
        "   different-ALT: ", nrow(da)
      )
    ) +
    scale_x_continuous(
      limits = c(0, info$genome_length),
      labels = function(x) sprintf("%.1f", x / 1e6),
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    coord_cartesian(ylim = c(-0.2, 1.5), clip = "off") +
    labs(x = "Pair-specific reference position (Mb)", y = NULL) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )
}

plots <- lapply(pairs, make_plot)
combined <- plots[[1]] / plots[[2]] +
  plot_annotation(
    title = "Discordant SNP positions and lifted Gubbins mask intervals",
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5))
  )

ggsave(out_png, combined, width = 14, height = 7, dpi = 300)
ggsave(out_pdf, combined, width = 14, height = 7)
