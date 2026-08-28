# Aim 1.1: simulated ONT variant-calling benchmark

This directory contains the organized Aim 1.1 simulation and caller-benchmark workflows. The final manuscript is authoritative where historical scripts and reconstructed environments differ.

## Workflow overview

```text
donor selection
    ↓
truth and mutant-reference generation
    ↓
Badread read simulation
    ↓
NanoPlot descriptive QC
    ↓
variant calling
    ├── DviONT / Clair3
    ├── DeepVariant
    └── Medaka
    ↓
vcfdist evaluation
    ↓
statistical analysis
```

Donor selection, truth generation, read simulation, descriptive QC, and variant calling are represented here. vcfdist evaluation and statistical analysis are shown only as the next stages and are not included yet.

## 1. Donor selection

MB9081 is the simulation reference (`../MB9081.fna`; BioSample SAMN28174088, SRA SRS12965117). Candidate *E. coli* genomes were screened against MB9081 with skani v0.2.1 and assessed for assembly quality with CheckM2. The final 40 unique donors comprise 10 genomes in each nominal ANI tier: 100%, 99.5%, 98.5%, and 97%.

- `donor_selection/donor_manifest.tsv` records final donor identifiers, public assembly metadata available in manuscript Table S5, skani ANI, reciprocal aligned percentages, and nominal tiers. `aligned_fraction_query` is the percentage of donor sequence aligned to MB9081; `aligned_fraction_ref` is the reciprocal percentage of MB9081 aligned to the donor. Despite the field names retained for clarity, values are percentages, as reported in the manuscript.
- `donor_selection/checkm2_selected_donors.tsv` is the supplied CheckM2 output for these 40 selected assemblies.

No historical donor-selection script or broad skani candidate-screening table was supplied, so neither has been reconstructed.

## 2. Truth and mutant-reference generation

`truth_generation/generate_truth_sets.lsf` runs `truth_generation/create_mutref_local.py` once for each predefined donor. Set the installation-specific variables at the start of the LSF script before submitting it.

The preserved workflow:

1. calculates donor ANI locally with skani;
2. selects a Minimap2 assembly preset by divergence (`asm5` at <=0.5%, `asm10` at >0.5% to <=3%, or `asm20` at >3%);
3. generates variants independently with Minimap2/paftools and MUMmer4/dnadiff;
4. retains concordant/intersected SNPs and normalized Minimap2-derived INDELs;
5. normalizes records and handles overlaps;
6. applies the resulting variants to MB9081 with bcftools consensus; and
7. validates reconstruction of MB9081 using an inverse VCF.

Output meanings are critical:

- `apply.vcf.gz` is the **forward benchmark truth** used to evaluate calls made after simulated reads are mapped to MB9081.
- `mutreference.fna` is the mutated reference produced by applying `apply.vcf.gz` to MB9081.
- `truth.vcf.gz` is the **inverse** callset used only for reconstruction/QC validation; it is not the caller-evaluation truth set.

## 3. Badread simulation

`read_simulation/simulate_badread_profiles.lsf` consumes each `truth_sets/<donor>/mutreference.fna`. Badread v0.4.1 generated five profiles at a target depth of approximately 80x:

| Repository profile | Manuscript description | Error model | Q-score model | Identity | Length |
| --- | --- | --- | --- | --- | --- |
| `R9_Albacore` | R9 fast | `nanopore2018` | `nanopore2018` | `85,95,5` | `15000,13000` |
| `R9.4.1_Guppy_HAC` | R9 hac | `nanopore2020` | `nanopore2020` | `92,98,3` | `15000,13000` |
| `R10_K14_simplex_SUP` | R10 simplex | `nanopore2023` | `nanopore2023` | `96,99,1.5` | `15000,13000` |
| `R10_K14_duplex_SUP` | R10 duplex | `nanopore2023` | `ideal` | `31,1` | `15000,13000` |
| `R10_K14_mixed_SUP` | R10 mixed | simplex + duplex | simplex + duplex | component settings above | `15000,13000` |

Every component uses `--glitches 10000,25,25`, `--junk_reads 1`, `--random_reads 1`, `--chimeras 1`, and disabled start/end adapter sequences. The mixed profile concatenates 64x simplex and 16x duplex output, for approximately 80x total. The R10 duplex profile is a Q30-like high-accuracy approximation, not a mechanistic duplex-chemistry simulation.

## Software environments

| Stage | Environment |
| --- | --- |
| Truth and mutant-reference generation | `environments/create_mutref.yaml` |
| Badread simulation | `environments/badread.yaml` |
| NanoPlot descriptive QC | `environments/nanoplot.yaml` |
| DviONT / Clair3 | `environments/dviont_env.yaml` |
| Minimap2/Winnowmap alignment before DeepVariant | `environments/deepvariant_alignment.yaml` |
| Medaka | `environments/medaka.yaml` |

The QC/caller YAMLs are practical reconstructed environments, not exact historical exports. Primary versions follow the final manuscript; resolved secondary dependencies are not historical evidence. DviONT itself and Clair3 model data remain external to this repository. DeepVariant runs from a locally supplied version 1.9.0 Apptainer-compatible image; the historical image-build command was not retained.

## 4. NanoPlot QC and variant calling

Edit the variables under `# Edit these` in the appropriate LSF, then submit it with `bsub < script.lsf`.

| Script | Edit | Requires |
| --- | --- | --- |
| `../shared/read_qc/nanoplot.lsf` | `READS_DIR`, `OUTPUT_DIR`, `NANOPLOT_ENV`, `THREADS` | NanoPlot 1.46.1 environment |
| `variant_calling/dviont_clair3.lsf` | paths, `DVIONT_ENV`, `ALIGNER`, model, threads | DviONT v0.3.1 environment and Clair3 model |
| `variant_calling/deepvariant_minimap2.lsf` | paths, alignment environment, image, threads/shards | Minimap2 2.30 and DeepVariant 1.9.0 image |
| `variant_calling/deepvariant_winnowmap.lsf` | paths, alignment environment, image, threads/shards | Winnowmap 2.03, Meryl 1.4.1, and DeepVariant 1.9.0 image |
| `variant_calling/medaka.lsf` | paths, environment, models, threads | Medaka 2.1.1 environment |

NanoPlot is descriptive QC only; it does not filter reads. DviONT uses single-sample `dviont call`: R9 profiles use `ont-legacy` (Minimap2 `map-ont`) and R10 profiles use `ont-q20` (Minimap2 `lr:hq`). The Aim 1.1 Clair3 benchmark callset is native `clair3/merge_output.vcf.gz`, without added filtering. Medaka uses the read-profile-specific models recorded in its LSF and was not benchmarked with Winnowmap.

## Later benchmark stages

vcfdist evaluation and statistics will be organized in a later pass. The manuscript reports vcfdist v2.6.4 and only unthresholded results (`Threshold = NONE`); no results are added here.

## Generated files

Donor FASTAs belong under the untracked `donors/` input directory, and generated truth sets and reads belong under the untracked `truth_sets/` output directory. Results belong under the untracked `results/` directory. Do not commit donor genomes, mutated references, FASTQs, BAM/CRAM files, generated VCFs, Clair3 or Medaka model data, container images, NanoPlot output, Conda installations, or LSF logs.
