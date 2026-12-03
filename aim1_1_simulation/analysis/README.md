# Final Aim 1.1 analysis

Run these scripts from this directory. The retained master evaluation workbook belongs
at `../results/evaluation/all_callers_aligners_results.xlsx`. The scripts read that
workbook and write figures and result tables to the current directory without modifying
the workbook. It contains the vcfdist summary rows needed by the scripts; raw VCFs and
per-comparison vcfdist directories are not retained in this repository.

The scripts are independent. The thesis reporting order is aligner comparison, pooled caller performance, Clair3 model comparison, then the ANI-stratified supplementary plots.

All final analyses filter to unthresholded vcfdist results (`Threshold = NONE`), as
specified in the final thesis.

- `caller_performance_plots.R` creates the pooled all-ANI caller-performance figure
  (Figure 3) from the `NONE` results.
- `caller_performance_by_ani.R` creates the four ANI-stratified supplementary figures
  (Figures S1-S4), using `Threshold = NONE`.
- `aligner_comparison.R` creates Figure 2 and Table S1. It compares profile-matched
  Minimap2 (R9 `map-ont`; R10 `lr:hq`) with Winnowmap using two-sided paired Wilcoxon
  tests and Holm correction separately across SNP and INDEL families.
- `clair3_model_comparison.R` creates Figure 4 and Tables S3-S4. It uses Friedman
  omnibus tests followed, where significant, by paired Wilcoxon tests with Bonferroni
  correction within each read-profile by variant-class family.

The R scripts require `readxl`, `dplyr`/`tidyr` (or `tidyverse`), `purrr`, `ggplot2`,
`writexl`, `scales`, `paletteer`, and `patchwork`. Package versions were not recoverable
from the thesis, so no exact historical R environment is claimed.

Load `readr` before sourcing `clair3_model_comparison.R` in a clean session. The script calls `write_csv()`. The caller plots use the `palettetown::salamence` palette through `paletteer`. See [retained results](../results/README.md) for the output inventory.
