# Archived Aim 2 · Lineage-aware SNP thresholds

These materials document the 492-isolate population-structure and SNP-threshold analyses described in Methods §§4.8–4.13 and Results §5.3 of the [final thesis](../../Thesis_Manuscript_MinhLe_Final.docx).

- [`scripts/`](scripts/) contains the cgMLST/chewBBACA, pHierCC/HCCeval, PopPUNK, lineage selection and reference preparation, DviONT cohort, Gubbins, SNP-distance, and threshold modeling workflows.
- [`metadata/`](metadata/) contains the 492-isolate cohort metadata. [`environments/`](environments/) contains Aim 2-specific environment specifications and exports.
- [`projection_inputs/`](projection_inputs/) contains the two group-reference Gubbins predictions also read by Aim 1.2. Aim 1.2 retains its pair-to-group PAFs and the outputs of its own overlap analysis.
- [`preliminary/`](preliminary/) contains cgMLST and Gubbins jobs for cohort profiling.

Set the job paths for your computing environment and supply the cohort inputs and generated outputs required by each job.
