#!/usr/bin/env Rscript
# Temporal model of within-patient SNP distance against days between isolates.
#
# Question: do masked within-host SNP distances grow with the time between the
# index and recurrent isolate, and does a gap-aware cutoff behave differently
# from the fixed cutoff of 15 SNPs?
#
# Usage (from the folder that holds R/ and aim2/):
#   Rscript R/temporal_model.R --scheme st                 # ST, all pairs
#   Rscript R/temporal_model.R --scheme st --fit-max 20    # ST, <=20 SNPs
#   Rscript R/temporal_model.R --scheme st --fit-max 15    # ST, <=15 SNPs (primary fit;)
#   Rscript R/temporal_model.R --scheme st --fit-max 10    # ST, <=10 SNPs
#   Rscript R/temporal_model.R --scheme hc1500                # all pairs
#
# Options (defaults in brackets)
#   --pairs    aim2/inputs/pair_methods.tsv          one row per designated pair: <scheme>_masked etc.
#   --gaps     aim2/inputs/pair_gap_days.tsv    pair_id, gap_days (index -> recurrent, days)
#   --scheme   st        which grouping scheme's distance to model
#   --measure  masked    distance column suffix (masked / unmasked)
#   --fit-max  none      keep only pairs with distance <= this before fitting
#   --fixed    15        fixed cutoff that the gap-aware cutoff is compared with
#   --min-gap 14  --max-gap 365   window; pairs with min-gap <= gap < max-gap are used
#   --out      aim2/temporal_R_<scheme>_<all|fitmax>
#
# Steps
#   1. Join pairs to their gap; keep pairs inside the window with a distance for --scheme.
#   2. Spearman rank correlation of distance vs gap (cor.test, asymptotic t p-value).
#   3. Poisson GLM, identity link (baseline SNPs + SNPs per year); its Pearson chi2 / df
#      is the overdispersion statistic. Falls back to a log link if identity fails.
#   4. Negative binomial (NB2) GLM, log link, MASS::glm.nb: dispersion estimated by
#      maximum likelihood (alpha = 1/theta; variance = mu + alpha * mu^2).
#      exp(slope * 365) = fold change per year, 95% Wald CI.
#   5. Gap-aware cutoff: 99th percentile of the fitted NB at each day, qnbinom(0.99, size = theta, mu).
#   6. Count within-host pairs above the fixed cutoff and above the gap-aware cutoff.

if (!isTRUE(l10n_info()$`UTF-8`)) invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
suppressPackageStartupMessages({ library(MASS); library(dplyr); library(readr) })

# Options: from the command line (Rscript ... --scheme hc1500 --fit-max 17), or, when run
# interactively in RStudio / the R console, from a list called TEMPORAL_OPTS set before
# sourcing, e.g.
#   setwd("/path/to/analysis_folder")
#   TEMPORAL_OPTS <- list(scheme = "hc1500", fit_max = 17)
#   source("R/temporal_model.R")
opt <- list(pairs = "aim2/inputs/pair_methods.tsv", gaps = "aim2/inputs/pair_gap_days.tsv",
            scheme = "st", measure = "masked", fit_max = NA, fixed = 15,
            min_gap = 14, max_gap = 365, out = NA)
args <- commandArgs(TRUE)
if (length(args) %% 2) stop("options come in pairs, e.g. --scheme st --fit-max 17")
for (i in seq_len(length(args) %/% 2) * 2 - 1) {
  k <- gsub("-", "_", sub("^--", "", args[i])); v <- args[i + 1]
  if (!k %in% names(opt)) stop("unknown option ", args[i])
  opt[[k]] <- if (is.numeric(opt[[k]]) || k == "fit_max") as.numeric(v) else v
}
if (exists("TEMPORAL_OPTS", inherits = TRUE)) {
  bad <- setdiff(names(TEMPORAL_OPTS), names(opt))
  if (length(bad)) stop("unknown option(s) in TEMPORAL_OPTS: ", paste(bad, collapse = ", "))
  opt[names(TEMPORAL_OPTS)] <- TEMPORAL_OPTS
}
for (f in c(opt$pairs, opt$gaps)) if (!file.exists(f))
  stop("cannot find ", f, " from ", getwd(),
       ". Set the working directory to the analysis folder, or give the full path.")
if (is.na(opt$out)) opt$out <- sprintf("aim2/temporal_R_%s_%s", opt$scheme,
                                       if (is.na(opt$fit_max)) "all" else opt$fit_max)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)

# ---- 1. data
col <- paste0(opt$scheme, "_", opt$measure)
PM  <- read_tsv(opt$pairs, show_col_types = FALSE, guess_max = 1e5)
G   <- read_tsv(opt$gaps, show_col_types = FALSE) |> select(pair_id, gap_days, gap_source)
D <- PM |> left_join(G, by = "pair_id") |>
  filter(!is.na(gap_days), gap_days >= opt$min_gap, gap_days < opt$max_gap, !is.na(.data[[col]]))
n_window <- nrow(D)
if (!is.na(opt$fit_max)) D <- D |> filter(.data[[col]] <= opt$fit_max)
y <- D[[col]]; gap <- D$gap_days
cat(sprintf("%s: %d pairs in [%g, %g) d, %d after fit-max %s\n", col, n_window, opt$min_gap,
            opt$max_gap, nrow(D), ifelse(is.na(opt$fit_max), "none", opt$fit_max)))

# ---- 2. Spearman
sp <- suppressWarnings(cor.test(gap, y, method = "spearman", exact = FALSE))

# ---- 3. Poisson (identity link) and overdispersion
pois <- tryCatch(glm(y ~ gap, family = poisson(link = "identity"),
                     start = c(max(mean(y), .1), .001), control = glm.control(maxit = 200)),
                 error = function(e) NULL)
if (is.null(pois) || !pois$converged) {
  pois_ok <- FALSE; pois <- glm(y ~ gap, family = poisson)
} else pois_ok <- TRUE
overdisp <- sum(residuals(pois, type = "pearson")^2) / df.residual(pois)

# ---- 4. negative binomial (NB2, log link)
nb    <- glm.nb(y ~ gap, control = glm.control(maxit = 500))
b0    <- unname(coef(nb)[1]); b1 <- unname(coef(nb)[2])
theta <- nb$theta; alpha <- 1 / theta
# 95% Wald CI for the slope. glm.nb's own standard errors treat theta as known;
# here the covariance comes from the full likelihood (intercept, slope and theta
# estimated jointly), which is what statsmodels reports and what Table 3 quotes.
# confint.default(nb) gives the slightly narrower theta-fixed interval.
nll <- function(p) -sum(dnbinom(y, size = exp(p[3]), mu = exp(p[1] + p[2] * gap), log = TRUE))
gr  <- function(p) {                               # analytic gradient of nll
  mu <- exp(p[1] + p[2] * gap); th <- exp(p[3]); r <- (y - mu) * th / (th + mu)
  -c(sum(r), sum(r * gap),
     th * sum(digamma(y + th) - digamma(th) + log(th / (th + mu)) + 1 - (y + th) / (th + mu)))
}
V   <- solve(optimHess(c(b0, b1, log(theta)), nll, gr, control = list(ndeps = rep(1e-6, 3))))
ci  <- b1 + c(-1, 1) * qnorm(.975) * sqrt(V[2, 2])
pct   <- function(mu, q) qnbinom(q, size = theta, mu = mu)

S <- tibble(scheme = opt$scheme, measure = opt$measure, fit_max = opt$fit_max,
            n_pairs = length(y), n_excluded_by_fit_max = n_window - length(y),
            spearman_rho = round(unname(sp$estimate), 4), spearman_p = signif(sp$p.value, 3),
            median_distance = median(y), max_distance = max(y),
            nb_intercept_snps = round(exp(b0), 3),
            nb_fold_per_year = round(exp(b1 * 365), 3),
            nb_fold_per_year_lo = round(exp(ci[1] * 365), 3), nb_fold_per_year_hi = round(exp(ci[2] * 365), 3),
            nb_alpha = round(alpha, 3),
            poisson_baseline_snps = if (pois_ok) round(unname(coef(pois)[1]), 3) else NA,
            poisson_snps_per_year = if (pois_ok) round(unname(coef(pois)[2]) * 365, 3) else NA,
            overdispersion_pearson_chi2_df = round(overdisp, 3))
write_tsv(S, file.path(opt$out, "temporal_summary.tsv"), na = "")

# ---- 5. curve by day (Figure 7 input)
days  <- 0:opt$max_gap
curve <- tibble(gap_days = days, fitted_mean = round(exp(b0 + b1 * days), 4),
                pct95 = pct(exp(b0 + b1 * days), .95), pct99 = pct(exp(b0 + b1 * days), .99))
write_tsv(curve, file.path(opt$out, "temporal_curve.tsv"))
cross_day <- curve$gap_days[curve$pct99 > opt$fixed][1]

# ---- 6. per pair, gap-aware vs fixed
P <- D |> mutate(fitted_mean = exp(b0 + b1 * gap_days),
                 pct99_at_gap = pct(fitted_mean, .99),
                 exceeds_fixed = .data[[col]] > opt$fixed,
                 exceeds_gap_aware = .data[[col]] > pct99_at_gap) |>
  select(pair_id, index, recurrent, ST, gap_days, gap_source, all_of(col),
         fitted_mean, pct99_at_gap, exceeds_fixed, exceeds_gap_aware) |>
  arrange(gap_days)
write_tsv(P, file.path(opt$out, "temporal_pairs.tsv"))

ref <- tibble(gap_days = c(30, 90, 180, 365)) |>
  mutate(fitted_mean = round(exp(b0 + b1 * gap_days), 3), pct99 = pct(exp(b0 + b1 * gap_days), .99))
write_tsv(ref, file.path(opt$out, "temporal_reference_thresholds.tsv"))

B <- P |> mutate(bin = cut(gap_days, c(0, 30, 60, 120, 365), right = TRUE,
                           labels = c("<=30 d", "31-60 d", "61-120 d", "121-365 d"))) |>
  group_by(bin) |> summarise(n = n(), median = median(.data[[col]]),
                             mean = round(mean(.data[[col]]), 2), max = max(.data[[col]]), .groups = "drop")
write_tsv(B, file.path(opt$out, "temporal_bins.tsv"))

# ---- readable summary
out <- c(
  sprintf("Temporal model (%s, %s), R %s, MASS %s", opt$scheme, opt$measure,
          getRversion(), packageVersion("MASS")),
  sprintf("pairs: %d; gap median %.0f d (IQR %.0f-%.0f), range %.0f-%.0f", length(y), median(gap),
          quantile(gap, .25), quantile(gap, .75), min(gap), max(gap)),
  sprintf("Spearman rho %+.3f, p %.3g", S$spearman_rho, sp$p.value),
  sprintf("NB2 (log link): %.2f SNPs at day 0, x%.2f per year (95%% CI %.2f-%.2f), alpha %.2f (theta %.2f)",
          exp(b0), exp(b1 * 365), exp(ci[1] * 365), exp(ci[2] * 365), alpha, theta),
  if (pois_ok) sprintf("Poisson (identity): %.2f SNPs baseline + %.2f SNPs/yr", coef(pois)[1], coef(pois)[2] * 365)
  else "Poisson (identity) did not converge; overdispersion from the log-link Poisson",
  sprintf("Overdispersion (Pearson chi2/df, Poisson): %.2f", overdisp),
  "NB 99th-percentile cutoff by gap:",
  sprintf("  %4d d: %d", ref$gap_days, ref$pct99),
  if (!is.na(cross_day)) sprintf("  first exceeds the fixed cutoff of %g at %d d", opt$fixed, cross_day)
  else sprintf("  never exceeds the fixed cutoff of %g within the window", opt$fixed),
  sprintf("Within-host pairs above the fixed cutoff (%g): %d/%d (%.1f%%)", opt$fixed,
          sum(P$exceeds_fixed), nrow(P), 100 * mean(P$exceeds_fixed)),
  sprintf("Within-host pairs above the gap-aware NB 99th percentile: %d/%d (%.1f%%)",
          sum(P$exceeds_gap_aware), nrow(P), 100 * mean(P$exceeds_gap_aware)))
writeLines(out, file.path(opt$out, "temporal_summary.txt")); cat(out, sep = "\n")
