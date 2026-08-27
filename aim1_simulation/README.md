# Aim 1.1: simulated ONT variant-calling benchmark

This directory contains the first-pass organization of the Aim 1.1 reproducibility workflow. The final manuscript is authoritative where historical scripts and final reported methods differ.

## Workflow overview

```text
donor selection
    ↓
truth and mutant-reference generation
    ↓
Badread read simulation
    ↓
NanoPlot QC
    ↓
variant calling
    ↓
vcfdist evaluation
    ↓
statistical analysis
```

Only donor selection, truth generation, and read simulation are organized in this pass. NanoPlot QC, variant calling, vcfdist evaluation, and statistical analysis are shown for context and will be added in later passes; no missing analysis has been recreated here.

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

The curated YAML files contain direct runtime requirements rather than every package present in the historical working environments. For example, recreate the truth-generation environment from the repository root with:

```bash
conda env create -f aim1_simulation/environments/create_mutref.yaml
```

The files in `environments/provenance/` are complete historical `conda list` snapshots retained only as version evidence; they are not intended as installation specifications. The create-mutref snapshot supports the versions pinned in its curated YAML. Its associated from-history export also listed `genome_updater` and `samtools`, but the preserved LSF supplies an existing donor with `-f` and the local script does not invoke SAMtools, so those unrelated or unnecessary packages are omitted. `ncbi-datasets-cli` is retained because the local script explicitly checks for its `datasets` executable even on this path. The much broader Badread working environment contained many tools from other analyses; only Python, Badread, and HTSlib (which supplies the script's final `bgzip` command) are included in the curated simulation environment.

The Badread snapshot records Badread 0.4.1 installed from PyPI, matching the final manuscript. The manuscript also reports skani 0.2.1 and bcftools 1.21; these agree with the create-mutref snapshot. It does not report versions for the other truth-generation dependencies, whose pins therefore come from that historical snapshot.

## Later benchmark stages

Later NanoPlot QC will summarize the simulated reads. In the final variant-calling benchmark, R9 profiles were aligned with Minimap2 `map-ont`, while R10 simplex, mixed, and duplex profiles used Minimap2 `lr:hq`. Clair3 was evaluated using its native `merge_output.vcf.gz`, without additional study-specific filtering. Final vcfdist v2.6.4 metrics used only unthresholded results (`Threshold = NONE`). Scripts and outputs for these later stages are intentionally outside this first pass.

## Generated files

Donor FASTAs belong under the untracked `donors/` input directory, and generated truth sets and reads belong under the untracked `truth_sets/` output directory. Do not commit donor genomes, mutated references, FASTQs, BAMs, generated VCFs, Conda environments, or LSF logs.
