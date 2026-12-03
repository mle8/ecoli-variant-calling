# E. coli ONT variant-calling reproducibility repository

The [thesis manuscript](Thesis_Manuscript_MinhLe_Final.docx) describes the scientific methods and results for the simulation benchmark, empirical validation, and lineage-aware SNP thresholds.

- [Aim 1.1 · Simulation benchmark](aim1_1_simulation/README.md) compares ONT alignment and variant-calling configurations against simulated truth. It contains the MB9081 reference chromosome, donor selection and simulation materials, caller and vcfdist scripts, and retained statistical tables, figure data, and figures.
- [Aim 1.2 · Empirical validation](aim1_2_validation/README.md) compares DviONT/Clair3 with matched Illumina/Snippy calls on common pair-specific references. It documents the primary SNP-callset comparison, manual discordance review, and detailed analyses of the two high-discordance pairs, with scripts, tables, and figures.
- [Sequencing metadata and QC](sequencing_metadata_qc/README.md) contains sequencing/run metadata and laboratory QC records, including Qubit measurements and DNA integrity numbers (DIN).
- [Archived Aim 2](archive/aim2/README.md) contains the lineage-aware SNP-threshold work, including the cohort metadata and analysis scripts. [Supporting field workflows](archive/field_workflows/README.md) contain shared sequencing and assembly preparation material.
