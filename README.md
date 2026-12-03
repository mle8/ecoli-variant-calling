# _E. coli_ ONT variant-calling reproducibility repository

Reproducibility scripts and analysis workflows for benchmarking Oxford Nanopore Technologies (ONT) variant calling and deriving lineage-aware SNP thresholds for *Escherichia coli* outbreak genomics.

## Workflows

- [`aim1_1_simulation/`](aim1_1_simulation/) contains the completed Aim 1.1 simulated-read benchmark: donor selection, truth generation, read simulation, read QC, variant calling, vcfdist evaluation, and statistical analysis and figures.
- [`callers_aligners_analysis/`](callers_aligners_analysis/) contains the retained Aim 1.1 benchmark workbook, statistical tables, and figures that support the caller and aligner comparison.
- [`discordance_analysis/`](discordance_analysis/) documents Aim 1.2 empirical ONT versus Illumina SNP concordance and the follow-up on two high-discordance pairs.
