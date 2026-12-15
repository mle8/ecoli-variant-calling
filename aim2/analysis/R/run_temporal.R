#!/usr/bin/env Rscript
# Runs every temporal-model fit used in the manuscript and writes the summary table.
#
#   Rscript R/run_temporal.R          (from the folder that holds R/ and aim2/)
#
# Inputs: aim2/inputs/pair_methods.tsv and aim2/inputs/pair_gap_days.tsv
# Each fit's full output goes to aim2/temporal_R_<scheme>_<all|20|15|10>/.

if (!isTRUE(l10n_info()$`UTF-8`)) invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
suppressPackageStartupMessages({ library(dplyr); library(readr) })
src_dir <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
                   if (length(a)) dirname(normalizePath(sub("^--file=", "", a))) else "R" })
setwd(normalizePath(file.path(src_dir, "..")))

FITS <- tribble(~scheme, ~fit_max, ~table3,
                "st",     NA,  TRUE,     # all pairs
                "st",     20,  TRUE,
                "st",     15,  TRUE,     # primary fit
                "st",     10,  TRUE,
                "hc1500", 15,  FALSE)    # HC1500 comparison, not in Table 3
out_dir <- function(s, f) sprintf("aim2/temporal_R_%s_%s", s, ifelse(is.na(f), "all", f))

for (i in seq_len(nrow(FITS))) {
  a <- c("R/temporal_model.R", "--scheme", FITS$scheme[i], "--out", out_dir(FITS$scheme[i], FITS$fit_max[i]))
  if (!is.na(FITS$fit_max[i])) a <- c(a, "--fit-max", FITS$fit_max[i])
  message("fit: ", paste(a[-1], collapse = " "))
  stopifnot(system2(file.path(R.home("bin"), "Rscript"), a, stdout = FALSE) == 0)
}

# ---- Table 3
T3 <- bind_rows(lapply(which(FITS$table3), function(i)
  read_tsv(file.path(out_dir(FITS$scheme[i], FITS$fit_max[i]), "temporal_summary.tsv"), show_col_types = FALSE))) |>
  transmute(scheme = toupper(scheme),
            fit_set = ifelse(is.na(fit_max), "All pairs", paste0("\u2264", fit_max, " SNPs")),
            pairs = n_pairs, rho = round(spearman_rho, 3), p = spearman_p,
            day0 = round(nb_intercept_snps, 2),
            fold = sprintf("%.1f (%.1f\u2013%.1f)", nb_fold_per_year, nb_fold_per_year_lo, nb_fold_per_year_hi),
            alpha = round(nb_alpha, 2), chi2df = round(overdispersion_pearson_chi2_df, 1))
names(T3) <- c("Scheme", "Fit set", "Pairs", "Spearman \u03c1", "P", "Distance at day 0 (SNPs)",
               "Fold change per year (95% CI)", "NB alpha", "Pearson \u03c7\u00b2/df (Poisson)")
dir.create("aim2/tables", recursive = TRUE, showWarnings = FALSE)
write_tsv(T3, "aim2/tables/Table3_temporal_R.tsv")
print(as.data.frame(T3))

