# _E. coli_ ONT variant-calling reproducibility repository

Reproducibility scripts and analysis workflows for benchmarking Oxford Nanopore Technologies (ONT) variant calling and deriving lineage-aware SNP thresholds for *Escherichia coli* outbreak genomics.

## Workflows

- [`aim1_1_simulation/`](aim1_1_simulation/) contains the completed Aim 1.1 simulated-read benchmark: donor selection, truth generation, read simulation, read QC, variant calling, vcfdist evaluation, and statistical analysis and figures.
- [`aim1_2_validation/`](aim1_2_validation/) contains the empirical ONT versus Illumina SNP concordance workflow and the evidence, structural-context, and Gubbins-mask analyses of the two high-discordance pairs.
