# Aim 1.1: simulated ONT variant-calling benchmark

This directory contains the reproducibility materials for the Aim 1.1 benchmark described in the final thesis. The [final thesis](../Thesis_Manuscript_MinhLe_Final.docx) is authoritative for reported software versions, models, and analysis settings.

## Workflow

```text
donor selection
    ↓
truth and mutant-reference generation
    ↓
Badread simulation
    ↓
NanoPlot descriptive QC
    ↓
variant calling (DviONT/Clair3, DeepVariant, Medaka)
    ↓
vcfdist evaluation
    ↓
statistical analysis and retained figures/tables
    ↓
selected DviONT configuration for Aim 1.2 and downstream SNP distances
```

The final R analyses use the same evaluation workbook independently. See [analysis](analysis/README.md) for a reporting order and [retained results](results/README.md) for the output inventory.

## Reference and donors

The [MB9081 chromosome](reference_genome/README.md) is the simulation reference. The 40 donors comprise 10 genomes in each nominal ANI tier (100%, 99.5%, 98.5%, and 97%). `donor_selection/donor_manifest.tsv` records donor identifiers, accessions, skani ANI, reciprocal aligned percentages, and ANI tiers. `donor_selection/checkm2_selected_donors.tsv` contains the corresponding CheckM2 results.

## Scripts

From the repository root, edit the variables under `# Edit these` in each LSF and submit it with `bsub < script.lsf`. The default reference path is `aim1_1_simulation/reference_genome/MB9081.fna`, relative to that working directory.

| Stage | Script | Runtime |
| --- | --- | --- |
| Truth generation | `truth_generation/generate_truth_sets.lsf` | `environments/create_mutref.yaml` |
| Read simulation | `read_simulation/simulate_badread_profiles.lsf` | `environments/badread.yaml` |
| Read QC | `../shared/read_qc/nanoplot.lsf` | `environments/nanoplot.yaml` |
| DviONT / Clair3 | `variant_calling/dviont_clair3.lsf` | `environments/dviont_env.yaml`, DviONT v0.3.1, Clair3 model data |
| DeepVariant / Minimap2 | `variant_calling/deepvariant_minimap2.lsf` | `environments/deepvariant_alignment.yaml`, DeepVariant 1.9.0 image |
| DeepVariant / Winnowmap | `variant_calling/deepvariant_winnowmap.lsf` | `environments/deepvariant_alignment.yaml`, DeepVariant 1.9.0 image |
| Medaka | `variant_calling/medaka.lsf` | `environments/medaka.yaml` |
| vcfdist evaluation | `evaluation/vcfdist_evaluation.lsf` | `environments/vcfdist.yaml` (vcfdist 2.6.4) |
| Statistical analysis and figures | `analysis/*.R` | R packages documented in `analysis/README.md` |

The environment YAMLs are installation specifications. Some were reconstructed and are not exact historical exports; the primary scientific tool versions follow the final manuscript.

## Analysis settings

- `generate_truth_sets.lsf` produces `apply.vcf.gz` (forward benchmark truth), `mutreference.fna` (simulation template), and `truth.vcf.gz` (inverse reconstruction check).
- Badread v0.4.1 simulates five approximately 80x profiles. R10 mixed combines 64x simplex and 16x duplex reads.
- NanoPlot v1.46.1 provides descriptive QC only; reads are not filtered.
- DviONT uses single-sample `dviont call`. R9 profiles use `ont-legacy` (Minimap2 `map-ont`); R10 profiles use `ont-q20` (Minimap2 `lr:hq`). The evaluated Clair3 v1.2.0 models are listed in `dviont_clair3.lsf`.
- The Clair3 benchmark callset is native `clair3/merge_output.vcf.gz`, without additional filtering.
- DeepVariant v1.9.0 uses `ONT_R104`. Winnowmap v2.03 uses a Meryl v1.4.1 weighted 15-mer list and `map-ont`.
- Medaka v2.1.1 uses the read-profile-specific models listed in `medaka.lsf`; no Winnowmap Medaka workflow was evaluated.
- `truth_sets/<sample>/apply.vcf.gz` is the benchmark truth; `truth.vcf.gz` is only the inverse reconstruction check.
- The evaluator uses native Clair3 `merge_output.vcf.gz`, DeepVariant `output.vcf.gz`, and Medaka `medaka.vcf.gz`. DeepVariant nonvariant records are removed before normalization, and SNPs and INDELs are evaluated separately.
- Final figures and statistics use unthresholded vcfdist rows (`Threshold = NONE`), not the `BEST` quality-threshold rows also emitted by vcfdist.
- Final paired aligner comparisons contrast profile-matched Minimap2 (`map-ont` for R9 and `lr:hq` for R10) with Winnowmap; Medaka is excluded because it performs its own Minimap2-based processing.
- The three Clair3 models are compared within each read-profile and variant-class family using Friedman omnibus tests and paired Wilcoxon post hoc tests with the manuscript-specified correction.

The thesis carried forward native Clair3-R10-bacteria calls from DviONT v0.3.1 with Minimap2 `ont-q20` for [Aim 1.2 empirical validation](../aim1_2_validation/README.md) and downstream SNP-distance modeling. Clair3-R10 was the secondary empirical comparator.

## Generated files

Generated truth sets, FASTQs, QC reports, alignments, VCFs, model data, container images, per-comparison vcfdist output, and LSF logs are excluded from version control. Retained final outputs are organized under `results/`; the master evaluation workbook belongs at `results/evaluation/all_callers_aligners_results.xlsx`.
