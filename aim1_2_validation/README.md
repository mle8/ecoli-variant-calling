# Aim 1.2: empirical ONT versus Illumina SNP concordance

This workflow measures SNP concordance in 12 within-patient sequential isolate pairs with matched ONT and Illumina sequencing. Both platforms used recurrent-isolate reads mapped to the same hybrid assembly of the index isolate. The validation pairs form a technical comparison set separate from the Aim 2 recurrence-screened cohort. The [final thesis](../Thesis_Manuscript_MinhLe_Final.docx), Methods §4.7 and Results §§5.2.1–5.2.5, defines the reported methods and interpretation. The [simulated benchmark](../aim1_1_simulation/README.md) provides the known-truth comparison that informed the choice of caller.

## Workflow

```text
12 index–recurrent pairs with matched recurrent ONT and Illumina reads
    ↓
native DviONT/Clair3 and final Snippy SNPs on the same index reference
    ↓
exact CHROM / POS / REF / ALT concordance → rank discordance by pair
    ├─ manual paired-read review of the lower-discordance candidates
    ↓
two high-discordance pairs
    ↓
atomized chromosome SNP comparison → Illumina evidence and ONT structural context
    ├─ raw Snippy evidence review and manual IGV inspection
    ├─ optional regional alignment review
    ├─ project DviONT-only sites to Aim 2 group coordinates for mask overlap
    └─ lift Aim 2 mask intervals back to pair coordinates for genome tracks
```

## Primary native-callset comparison

Methods §4.7 describes DviONT v0.3.1 with Minimap2 `ont-q20` and native Clair3 `merge_output.vcf.gz` for the primary Clair3-R10-bacteria and secondary Clair3-R10 models. It reports Illumina preprocessing with fastp v0.22.0, FastQC v0.12.1, and Kraken2 v2.1.6, followed by Snippy v4.0.2 with defaults on the same reference.

| Script | Role |
| --- | --- |
| [`variant_calling/dviont_snippy.lsf`](variant_calling/dviont_snippy.lsf) | Runs the two Clair3 models (v430 bacteria and v500) on recurrent ONT reads and Snippy on recurrent paired Illumina reads. Supply model directories, FASTQs and index FASTAs, and adapt site-specific LSF and Conda paths in a local copy. See the shared [DviONT](../envs/dviont_env.yaml), [Snippy](../envs/snippy_env.yaml), [fastp](../envs/fastp_env.yaml) and [Kraken2](../envs/kraken2_env.yaml) environment specifications. |
| [`variant_calling/snippy.lsf`](variant_calling/snippy.lsf) | Alternate Snippy-only job. It pairs MB13894 with MB14512. Table S6, the retained workbook and the combined job all list MB13894/MB14152. Use Table S6 as the validation pair list. |

[Thesis Table S6](../Thesis_Manuscript_MinhLe_Final.docx) lists the 12 pairs. [`metadata_updated_v5.tsv`](../metadata_updated_v5.tsv) provides broader isolate and pair metadata. [`scripts/dviont_self.lsf`](../scripts/dviont_self.lsf) uses same-sample consensus references and belongs to a separate QC workflow. [`scripts_aim2/run_gubbins_hiercc_groups.lsf`](../scripts_aim2/run_gubbins_hiercc_groups.lsf) describes upstream Aim 2 recombination masking. The two group-reference GFFs used here are already retained.

The primary comparison matches exact native SNP records on (contig, position, REF, ALT). For each model, report shared records and the DviONT-only and Snippy-only sets. Exact-call agreement divides shared records by the union of both callsets. Directional positive agreement relative to Snippy divides shared records by the Snippy count (shared + Snippy-only). Thesis Table 2 reports 1,707/1,713 (99.65%) for Clair3-R10-bacteria and 1,689/1,713 (98.60%) for Clair3-R10. Snippy is the orthogonal comparator. The two outliers, MB10129/MB16388 and MB17374/MB18413, contributed 2,676 of 2,749 (97.3%) primary discordant records in Table 3 and Figure 5, motivating secondary analysis. Native-record counts and atomized-position counts have different units and denominators.

[`Clair3_vs_Snippy_v2.xlsx`](results/tables/Clair3_vs_Snippy_v2.xlsx) retains 12 pair worksheets with v430, v500, and Snippy records. The repository has no all-pair native comparator, scripted outlier selection, or generation code for the primary thesis tables and Figure 5. The workbook preserves the comparison material, and the thesis gives the matching rule and reported summaries.

## Manual evidence review

The thesis describes paired ONT and Illumina alignment review of the 73 DviONT-only native records in the ten lower-discordance pairs (Figure 5B). The two outliers received separate IGV v2.19.5 review after atomization. Figures 6–7 illustrate regional and site-level inspection of callsets, alignments, coverage, mapping, clipping and split reads, local allele support, and assembly context. The block and IGV-locus exports help select regions for inspection. Evidence categories describe support and callability, and the review did not alter the native callset used downstream. The original IGV sessions and standalone review panels are absent from the checkout. The panels are available in the thesis DOCX.

## Outlier analysis scripts

| Stage | Script | Inputs and generated outputs |
| --- | --- | --- |
| 1. Compare outlier callsets and review evidence | [`discordance_analysis.py`](analysis/discordance_analysis.py) | Run once per outlier with the index FASTA and chromosome ID, native DviONT and final Snippy VCFs, matched Illumina/Snippy BAM and ONT BAM, and a separate output directory. Uses bcftools to normalize, split and atomize, then compares biallelic chromosome SNP positions (`PASS` or unfiltered) by allele set. Writes indexed atomized VCFs, all and discordant position TSVs, a discordant-site BED, and `summary.txt`. |
| 1a. Evidence and structural context within the same run | `discordance_analysis.py` | Uses samtools raw depth and quality-filtered Illumina pileup for DviONT-only sites. Defaults are 10× raw depth and MAPQ/base quality 20. Records low raw depth, no usable bases, or high (>0.80), intermediate (0.20–0.80), and low (<0.20) alternate-allele fraction. Writes pileup/depth intermediates, evidence TSVs, blocks and IGV loci, structural-break BEDs, and per-site and summary overlap TSVs. This is a descriptive structural-alignment screen, rather than formal structural-variant calling. Structural context uses split/supplementary alignments, clipping and large CIGAR events as descriptive signals. Optional `--raw-snippy-vcf` queries the raw FreeBayes callset and writes `raw_snippy_status.tsv`. |
| 2. Project sites and assess Gubbins overlap | [`project_gubbins_mask.py`](analysis/project_gubbins_mask.py) | Uses discordant positions, a CIGAR-tagged PAF (query = pair reference, target = Aim 2 group reference), a group-reference Gubbins prediction GFF, and optionally `discordant_evidence.tsv`. Projects DviONT-only sites, reports projectability and union-mask overlap, and lifts mask intervals back to pair coordinates. Writes per-site `*_gubbins_mask_overlap.tsv`, `*_gubbins_mask_overlap_summary.tsv`, and `*_lifted_gubbins_mask_intervals_pair_reference.tsv`. |
| 3. Plot genome tracks | [`make_aim12_genome_gubbins_track_internal_lanes.R`](analysis/make_aim12_genome_gubbins_track_internal_lanes.R) | Reads the retained position TSVs, GFFs and PAFs directly, independently lifts mask intervals, and writes the internal-lane PDF/PNG and lifted-interval TSVs under `aim12_genome_gubbins_track/`. This branch can start from the retained inputs. |
| Alternate track | [`plot_discordance_gubbins.R`](analysis/plot_discordance_gubbins.R) | Simpler track using the discordant-position and lifted-mask TSVs. Expects pair-specific subdirectories from stages 1–2 and writes `Aim1_2_discordant_SNPs_lifted_Gubbins_mask.{png,pdf}`. The retained simplified track uses different names. |
| Optional regional review | [`regional_blast.sh`](analysis/regional_blast.sh) | Takes a named locus, contig, start, end, index FASTA, recurrent assembly and output directory. Extracts a region with samtools, compares it against the reference and recurrent assembly with BLAST, and writes two hit TSVs and a regional Minimap2 PAF. Can follow locus selection from stage 1. No retained files bear its output names, and its use for a specific thesis panel is unclear. |

## Retained inputs and outputs

[`results/tables/`](results/tables/) holds the workbook, discordant positions, overlap summaries and lifted intervals. [`results/projection_inputs/`](results/projection_inputs/) holds the GFFs and PAFs used for coordinate projection. [`results/figures/`](results/figures/) holds the integrated and genome-track figures.

| Pair (index → recurrent) | Position TSV | Group-reference resources |
| --- | --- | --- |
| MB10129 → MB16388 | `discordant_positions_MB10129.tsv` | `MB3918_to_MB10129.paf` and `HC400_primary_B2_ST1193_like_cluster20_n60_pairs19.gubbins.recombination_predictions_MB10129.gff` |
| MB17374 → MB18413 | `discordant_positions_MB17374.tsv` | `MB10992_to_MB17374.paf` and `HC400_primary_B2_ST131_like_cluster8_n143_pairs52.gubbins.recombination_predictions_MB17374.gff` |

- The position TSVs retain 203 and 1,639 atomized discordant positions, respectively. The evidence classes in `<pair>_dviont_only_gubbins_mask_overlap_lifted.tsv` and the integrated summary (`Aim1_2_integrated_summary_table.{csv,tsv}`) support the evidence interpretation in thesis Table 4 and §5.2.3. The integrated CSV/TSV express evidence percentages among DviONT-only positions, whereas Table 4 uses all discordant positions. The full per-run evidence, pileups, and IGV session files behind Figures 6–7 are absent here.
- The per-pair `*_dviont_only_structural_overlap_summary.tsv` files support the descriptive structural-context analysis. The integrated PDF/PNG and CSV/TSV combine evidence, structural proximity, projection, and overlap. No committed script assembles these integrated products.
- The per-pair `*_gubbins_mask_overlap_lifted.tsv` and `*_gubbins_mask_overlap_summary.tsv` files preserve all-taxa and pair-taxa results. For the all-taxa union among projectable DviONT-only sites, the retained counts agree with thesis §5.2.4 (185/186 and 656/658). The 941 nonprojectable positions in MB17374/MB18413 have unknown overlap status. The historical summary TSV percentages use all DviONT-only positions as the denominator, while the thesis and integrated outputs report overlap among projectable sites.
- The two `*_lifted_gubbins_mask_intervals_pair_reference.tsv` tables accompany the retained genome-track figures. `aim12_simplified_gubbins_track.{pdf,png}` is another rendering. These illustrate the analysis underlying thesis Figure 8. The retained figures use different lanes or encodings from its projectable versus nonprojectable DviONT-only ticks. The generation paths for the unsuffixed and simplified retained renders are uncertain.

## Rerunning the analysis

Start in `aim1_2_validation/` and use separate scratch output directories. For a full rerun, recover the 12 pairs' input reads, index reference assemblies, and model files or the native callsets. Run the paired caller stage with local paths and the thesis tool versions, then reconstruct the exact native SNP comparison and outlier selection using §4.7. For each outlier, run `python3 analysis/discordance_analysis.py --help` for the required FASTA, VCF, BAM, chromosome and output arguments. Python uses the standard library and calls bcftools and samtools. The script creates missing FASTA/BAM indexes alongside the inputs, so supply writable copies or existing indexes. The optional regional branch also requires Bash, BLAST+ and Minimap2.

Run `python3 analysis/project_gubbins_mask.py --help` for the projection arguments. Supply the generated position TSV (or the corresponding retained copy), matching PAF and GFF, and optionally the generated evidence TSV. The existing PAFs and GFFs allow projection review without upstream Aim 2 alignments or rerunning Gubbins. From a scratch copy of the Aim 1.2 directory, run `Rscript analysis/make_aim12_genome_gubbins_track_internal_lanes.R` with the retained inputs at their documented relative paths. Both plotting scripts need `ggplot2`, `dplyr` and `patchwork`, and the internal-lane script also needs `stringr`. For the simpler plot, stage the inputs at the configured pair subpaths or adapt paths in a scratch copy.

## Reproducibility differences

- Thesis §5.2.4 reports 1,599/1,599 DviONT-only positions in or near structural breaks for MB17374/MB18413. The retained structural summary and integrated outputs report 1,590/1,599. Both sources report 186/186 for MB10129/MB16388. The origin of the nine-position difference is unresolved.
- The Python projection script merges the GFF intervals into a single union and exports different filenames and columns from the retained overlap tables, which include pair-taxa filtering. Its lifted interval header is `contig/start/end`, while the committed plotting TSVs use `start/end/pair_id`. The complete historical export procedure is absent.
- The internal-lane R plotter does its own mask lift. Its PAF parser does not process strand, and the MB17374 PAF includes reverse-strand rows. Use the strand-aware Python projection for tabulated overlap and identify the R output as a separate visualization.
- The raw FASTQs, outlier reference FASTAs, native VCFs, ONT and Illumina BAMs, raw FreeBayes VCFs, and complete manual-review material required for end-to-end reproduction are absent from the checkout.
