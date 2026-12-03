library(ggplot2)

# ============================================================
# Paths
# ============================================================

BASE <- "/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC/all_assemblies"
VARIANT_DIR <- file.path(BASE, "variant_calling_1")
META_FILE <- file.path(BASE, "metadata.tsv")

OUT_DIR <- file.path(VARIANT_DIR, "within_between_distance_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

STOP_GROUPS <- c(
  "STOP_PRIMARY",
  "STOP_EXPLORATORY",
  "STOP_TERMINAL_SIZE",
  "STOP_MAX_DEPTH"
)

# Include these too if you really want plots for excluded groups:
# STOP_GROUPS <- c(
#   "STOP_PRIMARY",
#   "STOP_EXPLORATORY",
#   "STOP_TERMINAL_SIZE",
#   "STOP_MAX_DEPTH",
#   "STOP_SMALL",
#   "STOP_PAIR_POOR"
# )

# ============================================================
# Helper functions
# ============================================================

clean_na <- function(x) {
  x <- trimws(as.character(x))
  x[x == "" | x == "NA" | x == "NaN" | x == "nan"] <- NA
  x
}

read_dist_matrix <- function(path) {
  mat <- read.delim(
    path,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  
  rownames(mat) <- trimws(rownames(mat))
  colnames(mat) <- trimws(colnames(mat))
  
  return(mat)
}

standardize_matrix_ids <- function(mat, meta) {
  rn <- rownames(mat)
  cn <- colnames(mat)
  
  # Matrix already uses clean IDs
  if (all(rn %in% meta$id) && all(cn %in% meta$id)) {
    return(mat)
  }
  
  # Matrix uses full_id
  if (all(rn %in% meta$full_id) && all(cn %in% meta$full_id)) {
    id_map <- setNames(meta$id, meta$full_id)
    rownames(mat) <- id_map[rownames(mat)]
    colnames(mat) <- id_map[colnames(mat)]
    return(mat)
  }
  
  warning("Matrix IDs do not perfectly match metadata id or full_id. Proceeding with intersected IDs.")
  return(mat)
}

build_pairwise_table <- function(dist_mat, meta, matrix_label, stop_group, group_id) {
  common_ids <- intersect(meta$id, rownames(dist_mat))
  common_ids <- intersect(common_ids, colnames(dist_mat))
  
  meta_sub <- meta[meta$id %in% common_ids, , drop = FALSE]
  dist_mat <- dist_mat[common_ids, common_ids, drop = FALSE]
  
  # True recurrent pair record_ids = at least one index and one recurrent
  candidate_record_ids <- unique(meta_sub$record_id[!is.na(meta_sub$record_id)])
  true_pair_record_ids <- c()
  
  for (rid in candidate_record_ids) {
    tmp <- meta_sub[meta_sub$record_id == rid, , drop = FALSE]
    
    if (any(tmp$first_serial == "0", na.rm = TRUE) &&
        any(tmp$first_serial == "1", na.rm = TRUE)) {
      true_pair_record_ids <- c(true_pair_record_ids, rid)
    }
  }
  
  true_pair_record_ids <- unique(true_pair_record_ids)
  
  # ------------------------------------------------------------
  # Within-patient: index vs recurrent from same record_id
  # ------------------------------------------------------------
  
  within_rows <- list()
  
  for (rid in true_pair_record_ids) {
    tmp <- meta_sub[meta_sub$record_id == rid, , drop = FALSE]
    
    index_ids <- tmp$id[tmp$first_serial == "0"]
    recurrent_ids <- tmp$id[tmp$first_serial == "1"]
    
    for (idx in index_ids) {
      for (rec in recurrent_ids) {
        if (idx %in% rownames(dist_mat) && rec %in% colnames(dist_mat)) {
          within_rows[[length(within_rows) + 1]] <- data.frame(
            stop_group = stop_group,
            group_id = group_id,
            matrix_type = matrix_label,
            comparison_id = paste(stop_group, group_id, matrix_label, "within", rid, idx, rec, sep = "|"),
            pair_type = "Within patient",
            record_id_1 = rid,
            record_id_2 = rid,
            sample1 = idx,
            sample2 = rec,
            sample1_role = "index",
            sample2_role = "recurrent",
            st1 = meta_sub$sequence_type[match(idx, meta_sub$id)],
            st2 = meta_sub$sequence_type[match(rec, meta_sub$id)],
            snp_distance = dist_mat[idx, rec],
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  
  within_df <- if (length(within_rows) > 0) {
    do.call(rbind, within_rows)
  } else {
    data.frame()
  }
  
  # ------------------------------------------------------------
  # Between-patients:
  # index isolates from recurrent pairs vs nonrecurrent index isolates
  # ------------------------------------------------------------
  
  recurrent_pair_index_ids <- meta_sub$id[
    meta_sub$record_id %in% true_pair_record_ids &
      meta_sub$first_serial == "0"
  ]
  
  nonrecurrent_index_ids <- meta_sub$id[
    is.na(meta_sub$first_serial)
  ]
  
  between_rows <- list()
  
  for (idx in recurrent_pair_index_ids) {
    for (nonrec in nonrecurrent_index_ids) {
      rid1 <- meta_sub$record_id[match(idx, meta_sub$id)]
      rid2 <- meta_sub$record_id[match(nonrec, meta_sub$id)]
      
      if (idx != nonrec &&
          idx %in% rownames(dist_mat) &&
          nonrec %in% colnames(dist_mat)) {
        
        between_rows[[length(between_rows) + 1]] <- data.frame(
          stop_group = stop_group,
          group_id = group_id,
          matrix_type = matrix_label,
          comparison_id = paste(stop_group, group_id, matrix_label, "between", idx, nonrec, sep = "|"),
          pair_type = "Between patients",
          record_id_1 = rid1,
          record_id_2 = rid2,
          sample1 = idx,
          sample2 = nonrec,
          sample1_role = "recurrent_pair_index",
          sample2_role = "nonrecurrent_index",
          st1 = meta_sub$sequence_type[match(idx, meta_sub$id)],
          st2 = meta_sub$sequence_type[match(nonrec, meta_sub$id)],
          snp_distance = dist_mat[idx, nonrec],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  
  between_df <- if (length(between_rows) > 0) {
    do.call(rbind, between_rows)
  } else {
    data.frame()
  }
  
  out <- rbind(between_df, within_df)
  
  if (nrow(out) == 0) {
    return(out)
  }
  
  out$pair_type <- factor(
    out$pair_type,
    levels = c("Between patients", "Within patient")
  )
  
  out$matrix_type <- factor(
    out$matrix_type,
    levels = c("Unmasked", "Gubbins-masked")
  )
  
  return(out)
}

make_distance_plot <- function(pairs_df, group_id, stop_group, out_prefix) {
  if (nrow(pairs_df) == 0) {
    warning(paste("No pairs to plot for", stop_group, group_id))
    return(NULL)
  }
  
  pairs_df$plot_y <- pairs_df$snp_distance + 1
  pairs_df$x_pos <- as.numeric(pairs_df$pair_type)
  # Use one matrix only so counts are not duplicated across facets
  count_df <- pairs_df[pairs_df$matrix_type == "Unmasked", , drop = FALSE]
  
  n_between <- sum(count_df$pair_type == "Between patients")
  n_within  <- sum(count_df$pair_type == "Within patient")
  
  x_labels <- c(
    paste0("Between patients\n(n=", format(n_between, big.mark = ","), " pairs)"),
    paste0("Within patient\n(n=", format(n_within, big.mark = ","), " pairs)")
  )
  
  median_df <- aggregate(
    snp_distance ~ matrix_type + pair_type,
    data = pairs_df,
    FUN = median
  )
  
  median_df$plot_y <- median_df$snp_distance + 1
  median_df$label <- format(round(median_df$snp_distance), big.mark = ",")
  median_df$label_x <- as.numeric(factor(
    median_df$pair_type,
    levels = c("Between patients", "Within patient")
  )) + 0.42
  
  fill_cols <- c(
    "Between patients" = "#CFE8C5",
    "Within patient" = "#D6EAF8"
  )
  
  point_cols <- c(
    "Between patients" = "#238B45",
    "Within patient" = "#2C7FB8"
  )
  
  y_breaks_raw <- c(
    0, 5, 10, 20, 50, 100, 200, 500,
    1000, 2000, 5000, 10000, 20000, 50000
  )
  
  readable_stop <- gsub("STOP_", "", stop_group)
  readable_stop <- gsub("_", " ", readable_stop)
  
  p <- ggplot(
    pairs_df,
    aes(
      x = x_pos,
      y = plot_y,
      fill = pair_type,
      color = pair_type,
      group = pair_type
    )
  ) +
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0.75,
      linewidth = 0.8,
      width = 0.65
    ) +
    geom_jitter(
      width = 0.30,
      height = 0,
      size = 1.5,
      alpha = 0.45
    ) +
    geom_text(
      data = median_df,
      aes(
        x = label_x,
        y = plot_y,
        label = label
      ),
      inherit.aes = FALSE,
      color = "black",
      fontface = "bold",
      size = 5,
      hjust = 0
    ) +
    facet_wrap(
      ~ matrix_type,
      scales = "free_y",
      nrow = 1,
      labeller = as_labeller(c(
        "Unmasked" = "Unmasked SNP distances (log scale)",
        "Gubbins-masked" = "Gubbins-masked SNP distances (log scale)"
      ))
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = x_labels,
      limits = c(0.6, 2.6)
    ) +
    scale_y_continuous(
      trans = "log10",
      breaks = y_breaks_raw + 1,
      labels = format(y_breaks_raw, big.mark = ",", scientific = FALSE)
    ) +
    scale_fill_manual(values = fill_cols) +
    scale_color_manual(values = point_cols) +
    labs(
      title = paste0(group_id, " (", tolower(readable_stop), "): within- vs between-patient SNP distances"),
      subtitle = "Index–recurrent pairs vs index–nonrecurrent comparisons",
      x = "",
      y = "SNP distance",
      caption = "Within patient = matched index–recurrent pairs sharing a record_id; between patients = index isolates from recurrent pairs compared against nonrecurrent index isolates."
    ) +
    theme_minimal(base_size = 15) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold",
        color = "black",
        size = 24
      ),
      plot.subtitle = element_text(
        color = "black",
        size = 16
      ),
      strip.text = element_text(
        face = "bold",
        color = "black",
        size = 15
      ),
      axis.title.y = element_text(
        color = "black",
        size = 14
      ),
      axis.text.x = element_text(
        color = "black",
        size = 13
      ),
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      panel.grid.major.y = element_line(
        color = "grey80",
        linetype = "dashed",
        linewidth = 0.4
      ),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.caption = element_text(
        color = "black",
        size = 10,
        hjust = 0
      ),
      plot.margin = margin(15, 20, 15, 20)
    )
  
  ggsave(
    paste0(out_prefix, "_within_between_box_jitter_log.png"),
    p,
    width = 14,
    height = 7.5,
    dpi = 800
  )
  
  ggsave(
    paste0(out_prefix, "_within_between_box_jitter_log.pdf"),
    p,
    width = 14,
    height = 7.5
  )
  
  return(p)
}

# ============================================================
# Read metadata
# ============================================================

meta <- read.delim(META_FILE, stringsAsFactors = FALSE, check.names = FALSE)

meta$id <- clean_na(meta$id)
meta$full_id <- clean_na(meta$full_id)
meta$record_id <- clean_na(meta$record_id)
meta$first_serial <- clean_na(meta$first_serial)
meta$sequence_type <- clean_na(meta$sequence_type)

meta <- meta[!is.na(meta$id), , drop = FALSE]
meta <- meta[!duplicated(meta$id), , drop = FALSE]

# ============================================================
# Loop over groups
# ============================================================

all_pairs_list <- list()
group_summary_rows <- list()

for (stop_group in STOP_GROUPS) {
  stop_dir <- file.path(VARIANT_DIR, stop_group)
  
  if (!dir.exists(stop_dir)) {
    message("Skipping missing stop group directory: ", stop_dir)
    next
  }
  
  group_dirs <- list.dirs(stop_dir, recursive = FALSE, full.names = TRUE)
  
  for (group_dir in group_dirs) {
    group_id <- basename(group_dir)
    
    unmasked_file <- file.path(
      group_dir,
      "dviont_cohort",
      "distances",
      "cohort.unmasked_snp_distance_matrix.tsv"
    )
    
    masked_file <- file.path(
      group_dir,
      "gubbins",
      paste0(group_id, ".gubbins_masked_snp_dists.tsv")
    )
    
    if (!file.exists(unmasked_file)) {
      message("Skipping ", stop_group, "/", group_id, ": missing unmasked matrix")
      next
    }
    
    if (!file.exists(masked_file)) {
      message("Skipping ", stop_group, "/", group_id, ": missing masked matrix")
      next
    }
    
    message("Processing ", stop_group, "/", group_id)
    
    plot_dir <- file.path(group_dir, "distance_plots")
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
    
    out_prefix <- file.path(plot_dir, group_id)
    
    unmasked_mat <- read_dist_matrix(unmasked_file)
    masked_mat <- read_dist_matrix(masked_file)
    
    unmasked_mat <- standardize_matrix_ids(unmasked_mat, meta)
    masked_mat <- standardize_matrix_ids(masked_mat, meta)
    
    unmasked_pairs <- build_pairwise_table(
      unmasked_mat,
      meta,
      "Unmasked",
      stop_group,
      group_id
    )
    
    masked_pairs <- build_pairwise_table(
      masked_mat,
      meta,
      "Gubbins-masked",
      stop_group,
      group_id
    )
    
    pairs_df <- rbind(unmasked_pairs, masked_pairs)
    
    if (nrow(pairs_df) == 0) {
      message("No valid pairwise comparisons for ", stop_group, "/", group_id)
      next
    }
    
    # Per-group output tables
    write.table(
      pairs_df,
      paste0(out_prefix, "_all_plotted_points.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write.table(
      masked_pairs,
      paste0(out_prefix, "_gubbins_masked_plotted_points.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    write.table(
      unmasked_pairs,
      paste0(out_prefix, "_unmasked_plotted_points.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    lowest_between <- pairs_df[pairs_df$pair_type == "Between patients", ]
    lowest_between <- lowest_between[order(
      lowest_between$matrix_type,
      lowest_between$snp_distance
    ), ]
    
    write.table(
      lowest_between,
      paste0(out_prefix, "_between_patient_distances_sorted.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    
    # Per-group plot
    make_distance_plot(
      pairs_df = pairs_df,
      group_id = group_id,
      stop_group = stop_group,
      out_prefix = out_prefix
    )
    
    # Summary rows
    for (mt in unique(as.character(pairs_df$matrix_type))) {
      for (pt in unique(as.character(pairs_df$pair_type))) {
        tmp <- pairs_df[
          as.character(pairs_df$matrix_type) == mt &
            as.character(pairs_df$pair_type) == pt,
        ]
        
        if (nrow(tmp) > 0) {
          group_summary_rows[[length(group_summary_rows) + 1]] <- data.frame(
            stop_group = stop_group,
            group_id = group_id,
            matrix_type = mt,
            pair_type = pt,
            n = nrow(tmp),
            min = min(tmp$snp_distance),
            median = median(tmp$snp_distance),
            mean = round(mean(tmp$snp_distance), 2),
            max = max(tmp$snp_distance),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    
    all_pairs_list[[length(all_pairs_list) + 1]] <- pairs_df
  }
}

# ============================================================
# Combined outputs
# ============================================================

if (length(all_pairs_list) > 0) {
  all_pairs <- do.call(rbind, all_pairs_list)
  
  write.table(
    all_pairs,
    file.path(OUT_DIR, "all_stop_groups_all_plotted_points.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  all_between <- all_pairs[all_pairs$pair_type == "Between patients", ]
  all_between <- all_between[order(
    all_between$stop_group,
    all_between$group_id,
    all_between$matrix_type,
    all_between$snp_distance
  ), ]
  
  write.table(
    all_between,
    file.path(OUT_DIR, "all_stop_groups_between_patient_distances_sorted.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

if (length(group_summary_rows) > 0) {
  group_summary <- do.call(rbind, group_summary_rows)
  
  write.table(
    group_summary,
    file.path(OUT_DIR, "all_stop_groups_distance_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  print(group_summary)
}

message("Done.")
message("Combined outputs written to: ", OUT_DIR)