#!/usr/bin/env Rscript

# ============================================================
# Aim 1.2 genome-track figure:
# Discordant SNP locations + lifted Gubbins mask overlay
# with SNP ticks plotted INSIDE the genome / mask track.
#
# Purpose:
# - Plot the pair-specific reference genome as a horizontal track.
# - Plot DviONT-only, Snippy-only, and same-position/different-ALT SNPs
#   inside the genome bar so Gubbins-mask overlap is visually obvious.
# - Lift Aim 2 Gubbins mask intervals from group-reference coordinates
#   back onto the Aim 1.2 pair-specific reference coordinates using PAF.
#
# Run from aim1_2_validation/. Inputs are the retained position TSVs, PAFs and archived GFFs.
# Outputs are lifted-mask TSVs and the genome-track PDF and PNG.
# Required packages:
# install.packages(c("ggplot2", "dplyr", "stringr", "patchwork"))
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(patchwork)
})

# -----------------------------
# Input files
# -----------------------------

pairs <- list(
  MB10129_MB16388 = list(
    label = "MB10129/MB16388",
    reference_label = "MB10129",
    discordant_positions = "results/tables/discordant_positions_MB10129.tsv",
    gubbins_gff = "../archive/aim2/projection_inputs/HC400_primary_B2_ST1193_like_cluster20_n60_pairs19.gubbins.recombination_predictions_MB10129.gff",
    paf = "results/projection_inputs/MB3918_to_MB10129.paf",
    genome_length = 4985966
  ),
  MB17374_MB18413 = list(
    label = "MB17374/MB18413",
    reference_label = "MB17374",
    discordant_positions = "results/tables/discordant_positions_MB17374.tsv",
    gubbins_gff = "../archive/aim2/projection_inputs/HC400_primary_B2_ST131_like_cluster8_n143_pairs52.gubbins.recombination_predictions_MB17374.gff",
    paf = "results/projection_inputs/MB10992_to_MB17374.paf",
    genome_length = 5128120
  )
)

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1] else "aim12_genome_gubbins_track"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Plot settings
# -----------------------------

col_dviont <- "#E67E22"
col_snippy <- "#2E86C1"
col_mask   <- "#2E8B57"
col_same   <- "#5F5F5F"
col_genome <- "#D9D9D9"

# Genome / mask track: all SNP marks will sit INSIDE this vertical range.
genome_ymin <- 0.00
genome_ymax <- 1.00

# Gubbins mask is slightly taller than the genome fill but still visually centered.
mask_ymin <- 0.00
mask_ymax <- 1.00

# Internal SNP lanes.
# Orange = top lane; blue = middle lane; gray = lower lane.
dviont_ymin <- 0.64
dviont_ymax <- 0.96

snippy_ymin <- 0.34
snippy_ymax <- 0.62

same_y <- 0.18

# Text annotation placement inside each panel.
left_label_y  <- 1.55
right_label_y <- 1.55
mask_label_y  <- 1.30

# -----------------------------
# Helper functions
# -----------------------------

merge_intervals <- function(df) {
  if (nrow(df) == 0) return(df)

  df <- df %>% arrange(start, end)

  merged <- list()
  cur_start <- df$start[1]
  cur_end <- df$end[1]

  for (i in seq_len(nrow(df))) {
    s <- df$start[i]
    e <- df$end[i]

    if (i == 1) next

    if (s <= cur_end + 1) {
      cur_end <- max(cur_end, e)
    } else {
      merged[[length(merged) + 1]] <- data.frame(start = cur_start, end = cur_end)
      cur_start <- s
      cur_end <- e
    }
  }

  merged[[length(merged) + 1]] <- data.frame(start = cur_start, end = cur_end)
  bind_rows(merged)
}

read_gubbins_gff <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^#", lines)]
  lines <- lines[nzchar(lines)]

  if (length(lines) == 0) {
    return(tibble(start = numeric(), end = numeric()))
  }

  parts <- strsplit(lines, "\t", fixed = TRUE)

  intervals <- lapply(parts, function(x) {
    if (length(x) < 5) return(NULL)
    s <- as.integer(x[4])
    e <- as.integer(x[5])
    tibble(start = min(s, e), end = max(s, e))
  })

  intervals <- bind_rows(intervals)

  if (nrow(intervals) == 0) {
    return(tibble(start = numeric(), end = numeric()))
  }

  intervals %>% arrange(start, end) %>% merge_intervals()
}

parse_cg_to_segments <- function(q_start, t_start, cg) {
  # PAF is 0-based half-open for q_start/t_start.
  # We create target -> query matched blocks.
  # For the PAFs here:
  #   query = Aim 1.2 pair-specific reference
  #   target = Aim 2 group reference
  #
  # Gubbins mask is in target/group-reference coordinates.
  # We lift target intervals to query/pair-reference coordinates.

  ops <- str_match_all(cg, "([0-9]+)([MID])")[[1]]

  if (nrow(ops) == 0) {
    return(tibble(t_start = numeric(), t_end = numeric(),
                  q_start = numeric(), q_end = numeric()))
  }

  q <- q_start
  t <- t_start
  segs <- list()

  for (i in seq_len(nrow(ops))) {
    len <- as.integer(ops[i, 2])
    op <- ops[i, 3]

    if (op == "M") {
      segs[[length(segs) + 1]] <- tibble(
        t_start = t,
        t_end = t + len,
        q_start = q,
        q_end = q + len
      )
      q <- q + len
      t <- t + len
    } else if (op == "I") {
      # insertion relative to target: consumes query only
      q <- q + len
    } else if (op == "D") {
      # deletion relative to target: consumes target only
      t <- t + len
    }
  }

  bind_rows(segs)
}

read_paf_segments <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  lines <- lines[!grepl("^#", lines)]

  if (length(lines) == 0) {
    stop("PAF file is empty: ", path)
  }

  segs <- list()

  for (line in lines) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]

    if (length(fields) < 12) next

    q_start <- as.integer(fields[3])
    t_start <- as.integer(fields[8])

    cg_field <- fields[grepl("^cg:Z:", fields)]

    if (length(cg_field) == 0) {
      segs[[length(segs) + 1]] <- tibble(
        t_start = as.integer(fields[8]),
        t_end   = as.integer(fields[9]),
        q_start = as.integer(fields[3]),
        q_end   = as.integer(fields[4])
      )
    } else {
      cg <- sub("^cg:Z:", "", cg_field[1])
      segs[[length(segs) + 1]] <- parse_cg_to_segments(q_start, t_start, cg)
    }
  }

  bind_rows(segs) %>% arrange(t_start, t_end)
}

lift_gubbins_intervals_to_pair_ref <- function(gubbins_intervals, paf_segments) {
  if (nrow(gubbins_intervals) == 0 || nrow(paf_segments) == 0) {
    return(tibble(start = numeric(), end = numeric()))
  }

  lifted <- list()

  for (i in seq_len(nrow(gubbins_intervals))) {
    s <- gubbins_intervals$start[i] - 1  # GFF is 1-based closed; convert to 0-based
    e <- gubbins_intervals$end[i]

    overlaps <- paf_segments %>% filter(t_end > s, t_start < e)

    if (nrow(overlaps) == 0) next

    for (j in seq_len(nrow(overlaps))) {
      ts <- overlaps$t_start[j]
      te <- overlaps$t_end[j]
      qs <- overlaps$q_start[j]

      os <- max(s, ts)
      oe <- min(e, te)

      if (oe <= os) next

      q1 <- qs + (os - ts)
      q2 <- qs + (oe - ts)

      lifted[[length(lifted) + 1]] <- tibble(
        start = q1 + 1,  # convert back to 1-based for plotting
        end = q2
      )
    }
  }

  if (length(lifted) == 0) {
    return(tibble(start = numeric(), end = numeric()))
  }

  bind_rows(lifted) %>%
    mutate(
      start2 = pmin(start, end),
      end2 = pmax(start, end)
    ) %>%
    transmute(start = start2, end = end2) %>%
    arrange(start, end) %>%
    merge_intervals()
}

make_pair_plot <- function(pair_name, info) {
  discordant <- read.delim(
    info$discordant_positions,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  gubbins <- read_gubbins_gff(info$gubbins_gff)
  paf_segments <- read_paf_segments(info$paf)
  lifted_masks <- lift_gubbins_intervals_to_pair_ref(gubbins, paf_segments)

  # Save lifted mask intervals for recordkeeping.
  write.table(
    lifted_masks,
    file.path(outdir, paste0(pair_name, "_lifted_gubbins_mask_intervals_pair_reference.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  plot_df <- discordant %>%
    mutate(
      category_label = case_when(
        CATEGORY == "dviont_only" ~ "DviONT-only SNP",
        CATEGORY == "snippy_only" ~ "Snippy-only SNP",
        CATEGORY == "same_position_different_allele" ~ "Same-position/different-ALT",
        TRUE ~ CATEGORY
      )
    )

  n_dviont <- sum(plot_df$CATEGORY == "dviont_only")
  n_snippy <- sum(plot_df$CATEGORY == "snippy_only")
  n_same <- sum(plot_df$CATEGORY == "same_position_different_allele")

  # Make internal SNP lanes.
  dviont_ticks <- plot_df %>%
    filter(CATEGORY == "dviont_only") %>%
    transmute(x = POS, xend = POS, y = dviont_ymin, yend = dviont_ymax)

  snippy_ticks <- plot_df %>%
    filter(CATEGORY == "snippy_only") %>%
    transmute(x = POS, xend = POS, y = snippy_ymin, yend = snippy_ymax)

  same_points <- plot_df %>%
    filter(CATEGORY == "same_position_different_allele") %>%
    transmute(x = POS, y = same_y)

  genome_len <- info$genome_length

  p <- ggplot() +
    # Genome backbone
    geom_rect(
      aes(xmin = 1, xmax = genome_len, ymin = genome_ymin, ymax = genome_ymax),
      fill = col_genome,
      color = "black",
      linewidth = 0.55
    ) +

    # Lifted Gubbins mask overlay, inside the genome track
    geom_rect(
      data = lifted_masks,
      aes(xmin = start, xmax = end, ymin = mask_ymin, ymax = mask_ymax),
      fill = col_mask,
      alpha = 0.30,
      color = col_mask,
      linewidth = 0.15
    ) +

    # SNP ticks inside the genome/mask track
    geom_segment(
      data = dviont_ticks,
      aes(x = x, xend = xend, y = y, yend = yend),
      color = col_dviont,
      linewidth = 0.65,
      alpha = 0.98
    ) +
    geom_segment(
      data = snippy_ticks,
      aes(x = x, xend = xend, y = y, yend = yend),
      color = col_snippy,
      linewidth = 0.85,
      alpha = 0.98
    ) +
    geom_point(
      data = same_points,
      aes(x = x, y = y),
      color = "black",
      fill = col_same,
      shape = 21,
      size = 2.9,
      stroke = 0.45
    ) +

    # Left-side pair label
    annotate(
      "text",
      x = genome_len * 0.005,
      y = left_label_y,
      hjust = 0,
      vjust = 0.5,
      fontface = "bold",
      size = 4.6,
      label = paste0(info$label, "  (reference: ", info$reference_label, ")")
    ) +

    # Right-side counts, moved away from mask label
    annotate(
      "text",
      x = genome_len * 0.995,
      y = right_label_y,
      hjust = 1,
      vjust = 0.5,
      fontface = "bold",
      size = 4.3,
      label = paste0(
        "DviONT-only: ", n_dviont,
        "    Snippy-only: ", n_snippy,
        "    Same-position/different-ALT: ", n_same
      )
    ) +

    # Gubbins-mask count under pair label
    annotate(
      "text",
      x = genome_len * 0.005,
      y = mask_label_y,
      hjust = 0,
      vjust = 0.5,
      size = 3.8,
      label = paste0("Lifted Gubbins mask intervals: ", nrow(lifted_masks), " regions")
    ) +

    scale_x_continuous(
      limits = c(0, genome_len),
      breaks = pretty(c(0, genome_len), n = 5),
      labels = function(x) sprintf("%.1f", x / 1e6),
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    coord_cartesian(ylim = c(-0.35, 1.70), clip = "off") +

    labs(
      x = "Pair-specific reference genome position (Mb)",
      y = NULL
    ) +

    theme_classic(base_size = 11) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.line.x = element_line(linewidth = 0.5),
      plot.margin = margin(12, 12, 12, 12)
    )

  list(plot = p, masks = lifted_masks, discordant = plot_df)
}

# -----------------------------
# Generate plots
# -----------------------------

results <- list()

for (pair_name in names(pairs)) {
  results[[pair_name]] <- make_pair_plot(pair_name, pairs[[pair_name]])
}

legend_plot <- ggplot() +
  geom_rect(
    aes(xmin = 0.00, xmax = 0.70, ymin = 0.18, ymax = 0.52),
    fill = col_mask,
    alpha = 0.30,
    color = col_mask
  ) +
  geom_segment(
    aes(x = 1.25, xend = 1.25, y = 0.17, yend = 0.55),
    color = col_dviont,
    linewidth = 1.1
  ) +
  geom_segment(
    aes(x = 2.25, xend = 2.25, y = 0.17, yend = 0.55),
    color = col_snippy,
    linewidth = 1.1
  ) +
  geom_point(
    aes(x = 3.35, y = 0.36),
    color = "black",
    fill = col_same,
    shape = 21,
    size = 3.2
  ) +
  annotate("text", x = 0.78, y = 0.35, label = "Lifted Gubbins mask", hjust = 0, size = 4) +
  annotate("text", x = 1.35, y = 0.35, label = "DviONT-only SNP", hjust = 0, size = 4) +
  annotate("text", x = 2.35, y = 0.35, label = "Snippy-only SNP", hjust = 0, size = 4) +
  annotate("text", x = 3.45, y = 0.35, label = "Same-position/different-ALT", hjust = 0, size = 4) +
  xlim(0, 5.2) +
  ylim(0, 0.75) +
  theme_void()

combined_plot <-
  legend_plot /
  results$MB10129_MB16388$plot /
  results$MB17374_MB18413$plot +
  plot_layout(heights = c(0.28, 1, 1)) +
  plot_annotation(
    title = "Relative genome locations of discordant SNPs and lifted Gubbins mask intervals",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5)
    )
  )

# -----------------------------
# Save outputs
# -----------------------------

png_out <- file.path(outdir, "Aim1_2_discordant_SNPs_lifted_Gubbins_mask_genome_track_internal_lanes.png")
pdf_out <- file.path(outdir, "Aim1_2_discordant_SNPs_lifted_Gubbins_mask_genome_track_internal_lanes.pdf")

ggsave(png_out, combined_plot, width = 14, height = 8, dpi = 300)
ggsave(pdf_out, combined_plot, width = 14, height = 8)

message("Wrote:")
message("  ", png_out)
message("  ", pdf_out)
message("  ", file.path(outdir, "MB10129_MB16388_lifted_gubbins_mask_intervals_pair_reference.tsv"))
message("  ", file.path(outdir, "MB17374_MB18413_lifted_gubbins_mask_intervals_pair_reference.tsv"))
