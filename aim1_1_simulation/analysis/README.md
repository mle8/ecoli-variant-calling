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
  (Figure 3) from the `NONE` results. The historical `BEST` diagnostic output was
  removed because it was not part of the final analysis.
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

## Earlier analyses

The older aligner heatmap, Clair3 comparison, and ANI-stratified scripts were consolidated into `aligner_comparison.R`, `clair3_model_comparison.R`, and `caller_performance_by_ani.R`. Their differences were the workbook path and commented package-install examples. [Retained results](../results/README.md) lists the associated plots and tables.

The two scripts under `legacy/` also run from `analysis/`. Use a scratch copy to keep their outputs separate.

- `legacy/DviONT_F1_plots_all_ANI_selected_aligners.R` produces pooled plots and source data for both `NONE` and the historical `BEST` diagnostic. The final pooled figure uses `NONE`.
- `legacy/DviONT_aligner_statistical_analysis_edited.R` compares three R9 aligner presets with Friedman and paired Wilcoxon tests and Bonferroni adjustment. For R10 it compares `lr:hq` with Winnowmap using paired Wilcoxon tests and raw p-values. The R9 subset uses labels with spaces, while the workbook and factor levels use underscores. Retained R9 CSVs have rows with underscores, and the retained Friedman CSV omits the current adjusted-p column. Treat those outputs as historical exports. The final aligner comparison uses the profile-matched Wilcoxon/Holm analysis above.

Load `readr` before sourcing `clair3_model_comparison.R` in a clean session. It calls `write_csv()` without importing it. The two caller plots use the `palettetown::salamence` palette through `paletteer`.
