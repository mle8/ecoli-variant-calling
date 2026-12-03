# Retained Aim 1.1 outputs

[The final thesis](../../Thesis_Manuscript_MinhLe_Final.docx) reports the unthresholded (`NONE`) benchmark. The R scripts and the reporting order are documented in [analysis](../analysis/README.md).

| Analysis | Retained files | Thesis use |
| --- | --- | --- |
| vcfdist evaluation | [`evaluation/`](evaluation/) contains per-ANI Clair3 summary TSVs and the master `all_callers_aligners_results.xlsx`. The workbook covers all evaluated callers and contains TP, FP, FN, precision, recall, and F1 by sample, read profile, aligner, variant class and threshold. | Common input to the final R analyses |
| Minimap2 versus Winnowmap | [Figures](figures/) include `Minimap2_vs_Winnowmap_heatmap_combined_orange.{pdf,png}` and separate SNP and INDEL heatmaps. [Tables](tables/) include the main and supplemental CSVs and `Minimap2_vs_Winnowmap_analysis_tables.xlsx`. [Figure data](figure_data/) includes `Minimap2_vs_Winnowmap_heatmap_data.csv`. | Figure 2 and Table S1 |
| Caller performance | `F1_scores_all_ANI_NONE_selected_aligners.{pdf,png}`, matching source CSV, and `F1_main_figure_summary_table.xlsx`. The four `F1_scores_ANI*_NONE_selected_aligners.{pdf,png}` sets have per-bin CSVs and a combined ANI plot-data CSV. | Figure 3 and Figures S1–S4 |
| Clair3 model comparison | `Clair3_model_comparison_heatmap_combined.{pdf,png}`, separate SNP and INDEL heatmaps, heatmap-data CSV, `Clair3_Friedman_results.csv`, `Clair3_pairwise_Wilcoxon_Bonferroni_results.csv`, and `Clair3_model_statistical_analysis.xlsx`. | Figure 4 and Tables S3–S4 |
| Simulated donors | `Table_1_simulated_donor_genome_characteristics.xlsx`. | Table 1 |

## Historical and diagnostic outputs

- `F1_scores_all_ANI_BEST_selected_aligners` PDF, PNG and source CSV use the vcfdist `BEST` quality threshold. They are retained as diagnostics.
- The `R9_*_NONE.csv` and `R10_wilcoxon_results_NONE.csv` tables, R9 and R10 delta plots, and `DviONT_statistical_results.xlsx` come from the earlier aligner comparisons. The `all_callers_aligners_NONE_threshold_analysis.xlsx` and `all_callers_aligners_statistical_analysis.xlsx` workbooks retain earlier analyses and audit sheets. The workbook assembly procedure is undocumented.
- The combined Minimap2/Winnowmap PDF without `_orange` and the `_combined_new.png` are alternate renderings with an unclear generating revision. The current script writes the `_combined_orange` files.

The former top-level caller/aligner directory contained 27 byte-identical copies of files already in these result folders. The existing copies are canonical. Unique tables, figure data and figures were moved into the same result folders with their original filenames. Generated sequencing intermediates remain outside version control.
