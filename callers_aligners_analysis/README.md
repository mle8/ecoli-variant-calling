# Retained caller and aligner benchmark analysis

This directory contains the evaluation workbook, analysis scripts, and retained products for the simulated ONT benchmark described in Aim 1.1 of the [final thesis](../Thesis_Manuscript_MinhLe_Final.docx). It provides the performance evidence used alongside the [Aim 1.2 empirical validation](../discordance_analysis/README.md). See the [Aim 1.1 workflow](../aim1_1_simulation/README.md) for simulation, calling, and vcfdist evaluation, and the [final analysis README](../aim1_1_simulation/analysis/README.md) for the scripts designated for thesis reproduction.

## Workflow

```text
simulated query and truth callsets → vcfdist summaries
    ↓
all_callers_aligners_results.xlsx
    ├─ pooled and ANI-stratified caller performance
    ├─ paired Minimap2 versus Winnowmap comparisons
    ├─ paired Clair3 model comparisons
    └─ exploratory R9/R10 aligner analyses
```

The five scripts read the same workbook independently. For a reporting sequence, use the paired aligner analysis first (Figure 2), pooled caller performance next (Figure 3), then the Clair3 model comparison (Figure 4) and ANI plots (Figures S1–S4). The exploratory aligner analysis is a separate branch.

## Inputs and analysis settings

`all_callers_aligners_results.xlsx` contains the vcfdist summary rows by sample, ANI, read profile (`Tier`), caller/model, aligner, variant class, and threshold. It includes TP, FP, FN, precision, recall, and F1. The figures and tests here use F1, with SNPs and INDELs handled separately. Final thesis results use `Threshold = NONE`. Pooled plots and paired tests combine the four ANI tiers, and the stratified plots use the nominal 100%, 99.5%, 98.5%, and 97% bins.

The selected Minimap2 preset is `map-ont` for R9 fast/hac and `lr:hq` for R10 simplex/mixed/duplex. Medaka uses its own Minimap2-based processing and appears in the caller plots only. Paired comparisons use matched donor samples. The thesis carried forward native Clair3-R10-bacteria via DviONT v0.3.1 with Minimap2 `ont-q20` for empirical validation and downstream SNP-distance modeling. Clair3-R10 was the secondary empirical comparison.

## Scripts and retained outputs

| Script | Analysis | Retained outputs and thesis use |
| --- | --- | --- |
| `Minimap2_vs_Winnowmap_heatmap_analysis.R` | Compares profile-matched Minimap2 with Winnowmap for three Clair3 models and DeepVariant. Reports paired F1 differences as Minimap2 minus Winnowmap, with two-sided paired Wilcoxon tests and Holm correction separately across the SNP and INDEL families. | Figure 2 and Table S1 evidence: `Minimap2_vs_Winnowmap_heatmap_combined_orange.{pdf,png}`, separate `*_heatmap_SNP.png` and `*_heatmap_INDEL.png`, `Main_Minimap2_vs_Winnowmap_summary.csv`, `Supplemental_Minimap2_vs_Winnowmap_full_results.csv`, `Minimap2_vs_Winnowmap_heatmap_data.csv`, and `Minimap2_vs_Winnowmap_analysis_tables.xlsx`. |
| `DviONT_F1_plots_all_ANI_selected_aligners.R` | Plots pooled F1 by caller and read profile for SNPs and INDELs. Exports both unthresholded `NONE` and quality-optimized `BEST` diagnostics. | `F1_scores_all_ANI_{NONE,BEST}_selected_aligners.{pdf,png}` and matching `*_data.csv`. The `NONE` set supports Figure 3. |
| `Clair3_Friedman_Wilcoxon_Bonferroni_heatmap.R` | Compares Clair3-R10-bacteria, Clair3-R10, and Clair3-R9 on the selected Minimap2 preset. Runs a Friedman test for each read-profile × variant-class family, computes the three paired Wilcoxon comparisons with Bonferroni correction within each family, and marks adjusted significance in the heatmap only when the omnibus test is significant. | Figure 4 and Tables S3–S4 evidence: `Clair3_model_comparison_heatmap_combined.{pdf,png}`, separate SNP/INDEL PNGs, `Clair3_Friedman_results.csv`, `Clair3_pairwise_Wilcoxon_Bonferroni_results.csv`, `Clair3_model_comparison_heatmap_data.csv`, and `Clair3_model_statistical_analysis.xlsx`. |
| `DviONT_F1_plots_by_ANI_bin.R` | Repeats the selected-aligner caller plots within each ANI bin using `NONE`. | Figures S1–S4 evidence: per-bin `F1_scores_ANI{100,99.5,98.5,97}_NONE_selected_aligners.{pdf,png}` and matching `*_data.csv`, plus `F1_scores_by_ANI_NONE_selected_aligners_all_plot_data.csv`. |
| `DviONT_aligner_statistical_analysis_edited.R` | Earlier aligner analysis. Compares all three R9 aligner presets with Friedman and paired Wilcoxon tests (Bonferroni adjustments) and compares R10 `lr:hq` with Winnowmap using paired Wilcoxon tests with raw p-values. Includes descriptive statistics and paired-delta plots. | `R9_{friedman_results,wilcoxon_posthoc,descriptive_statistics}_NONE.csv`, `R10_wilcoxon_results_NONE.csv`, `R9_profile_matched_Minimap2_vs_Winnowmap_delta_plot.png`, `R9_all_pairwise_delta_plot.png`, `R10_lr-hq_vs_Winnowmap_delta_plot.png`, and `DviONT_statistical_results.xlsx`. The Holm analysis above supports the final paired comparison. |

Brace notation lists alternative filenames or extensions. The older `Minimap2_vs_Winnowmap_heatmap_combined.pdf` and `Minimap2_vs_Winnowmap_heatmap_combined_new.png` are alternate renderings whose generating revision is unclear. The current aligner script writes the `_combined_orange` files.

`F1_main_figure_summary_table.xlsx` contains descriptive summaries associated with Figure 3. `Table_1_simulated_donor_genome_characteristics.xlsx` provides donor context for thesis Table 1. The `all_callers_aligners_NONE_threshold_analysis.xlsx` and `all_callers_aligners_statistical_analysis.xlsx` workbooks retain earlier analyses and audit sheets, including preset and completeness checks. No script here writes those four workbooks. `Thumbs.db` is a Windows thumbnail cache.

## Rerunning the analysis

Run `Rscript <script.R>` from a scratch copy of this directory with the workbook and scripts together. The scripts resolve the workbook from their working directory and write outputs there using the retained filenames. For the organized Aim 1.1 scripts, follow their README and place a copy of the workbook at the documented `aim1_1_simulation/results/evaluation/` location.

The scripts here use R with `readxl`, `tidyverse` (including `dplyr`, `tidyr`, `purrr`, `ggplot2`, `stringr`, and `readr`), `writexl`, `scales`, and `paletteer` with the `palettetown::salamence` palette. Load `readr` before sourcing the Clair3 heatmap script in a clean R session because it calls `write_csv()` without importing it. Exact historical R package versions are unavailable.

The exploratory R9 script filters for labels with spaces while the workbook and its factor levels use underscores. Its retained R9 CSVs contain rows with underscores, and the retained Friedman CSV lacks the current script's adjusted-p column. Treat those files as historical exports. Rebuilding the master workbook from scratch requires the upstream callsets and vcfdist summaries described in Aim 1.1. This directory retains the compiled workbook, figures, and compact tables.
