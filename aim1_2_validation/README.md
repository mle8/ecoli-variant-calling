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

Use [the 12 validation pairs](variant_calling/pairs.tsv) from thesis Table S6. [The cohort metadata](../archive/aim2/metadata/metadata_updated_v5.tsv) also provides isolate and pair context. Run [`dviont.sh`](variant_calling/dviont.sh) and [`snippy.sh`](variant_calling/snippy.sh) once per pair, using the same index FASTA and the respective recurrent-isolate reads.

From `aim1_2_validation/`, set the paths for your data and activate each tool's environment before its command. The [environment specifications](environments/) describe dependencies. Install DviONT v0.3.1 and obtain the two model directories separately. Use Snippy v4.0.2.

```bash
export INDEX=MB10129 RECURRENT=MB16388
export REFERENCE=/path/to/MB10129.fasta OUTDIR=/path/to/calls
export ONT_READS=/path/to/MB16388.fastq.gz
export MODEL_V430=/path/to/r1041_e82_400bps_sup_v430_bacteria_finetuned
export MODEL_V500=/path/to/r1041_e82_400bps_sup_v500
bash variant_calling/dviont.sh

# In the Snippy environment, in the same shell with the shared variables above.
export ILLUMINA_R1=/path/to/MB16388_R1.fastq.gz
export ILLUMINA_R2=/path/to/MB16388_R2.fastq.gz
bash variant_calling/snippy.sh
```

The caller scripts use eight threads by default. DviONT writes under `dviont_v430/<index>_<recurrent>/` and `dviont_v500/<index>_<recurrent>/`. Snippy writes under `snippy/<index>_<recurrent>/`.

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
| 3. Plot genome tracks | [`make_aim12_genome_gubbins_track_internal_lanes.R`](analysis/make_aim12_genome_gubbins_track_internal_lanes.R) | Reads the retained position TSVs, GFFs and PAFs directly, independently lifts mask intervals, and writes the internal-lane PDF/PNG and lifted-interval TSVs under the requested output directory (default `aim12_genome_gubbins_track/`). This branch can start from the retained inputs. |
| Optional regional review | [`regional_blast.sh`](analysis/regional_blast.sh) | Takes a named locus, contig, start, end, index FASTA, recurrent assembly and output directory. Extracts a region with samtools, compares it against the reference and recurrent assembly with BLAST, and writes two hit TSVs and a regional Minimap2 PAF. Can follow locus selection from stage 1. No retained files bear its output names, and its use for a specific thesis panel is unclear. |

## Retained inputs and outputs

[`results/tables/`](results/tables/) holds the workbook, discordant positions, overlap summaries and lifted intervals. [`results/projection_inputs/`](results/projection_inputs/) holds the pair-to-group PAFs. [The Aim 2 archive](../archive/aim2/projection_inputs/) holds the group-reference GFFs. [`results/figures/`](results/figures/) holds the integrated and genome-track figures.

| Pair (index → recurrent) | Position TSV | Group-reference resources |
| --- | --- | --- |
| MB10129 → MB16388 | `discordant_positions_MB10129.tsv` | `MB3918_to_MB10129.paf` and `HC400_primary_B2_ST1193_like_cluster20_n60_pairs19.gubbins.recombination_predictions_MB10129.gff` |
| MB17374 → MB18413 | `discordant_positions_MB17374.tsv` | `MB10992_to_MB17374.paf` and `HC400_primary_B2_ST131_like_cluster8_n143_pairs52.gubbins.recombination_predictions_MB17374.gff` |

- The position TSVs retain 203 and 1,639 atomized discordant positions, respectively. The evidence classes in `<pair>_dviont_only_gubbins_mask_overlap_lifted.tsv` and the integrated summary (`Aim1_2_integrated_summary_table.{csv,tsv}`) support the evidence interpretation in thesis Table 4 and §5.2.3. The integrated CSV/TSV express evidence percentages among DviONT-only positions, whereas Table 4 uses all discordant positions. The full per-run evidence, pileups, and IGV session files behind Figures 6–7 are absent here.
- The per-pair `*_dviont_only_structural_overlap_summary.tsv` files support the descriptive structural-context analysis. The integrated PDF/PNG and CSV/TSV combine evidence, structural proximity, projection, and overlap. No committed script assembles these integrated products.
- The per-pair `*_gubbins_mask_overlap_lifted.tsv` and `*_gubbins_mask_overlap_summary.tsv` files preserve all-taxa and pair-taxa results. For the all-taxa union among projectable DviONT-only sites, the retained counts agree with thesis §5.2.4 (185/186 and 656/658). The 941 nonprojectable positions in MB17374/MB18413 have unknown overlap status. The historical summary TSV percentages use all DviONT-only positions as the denominator, while the thesis and integrated outputs report overlap among projectable sites.
- The two `*_lifted_gubbins_mask_intervals_pair_reference.tsv` tables accompany the retained genome-track figures. These illustrate the analysis underlying thesis Figure 8. The retained figures use different lanes or encodings from its projectable versus nonprojectable DviONT-only ticks. The generating revision for the unsuffixed rendering is uncertain.

## Rerunning the analysis

After the primary comparison and outlier selection, use Python 3, bcftools and samtools for each outlier. Supply the contig name exactly as it appears in the index FASTA. The script creates missing FASTA/BAM indexes, so use writable copies or existing indexes. The example uses the primary Clair3 model and the existing thresholds. Add `--raw-snippy-vcf /path/to/snps.raw.vcf` for the raw FreeBayes evidence review.

```bash
PAIR=MB10129_MB16388
REVIEW_DIR=/path/to/review/"$PAIR"
python3 analysis/discordance_analysis.py \
  --pair "$PAIR" --reference /path/to/MB10129.fasta --chromosome MB10129_chromosome \
  --dviont-vcf /path/to/clair3/merge_output.vcf.gz --snippy-vcf /path/to/snps.vcf \
  --snippy-bam /path/to/snps.bam --ont-bam /path/to/ont.bam --output "$REVIEW_DIR"

python3 analysis/project_gubbins_mask.py \
  --pair "$PAIR" --discordant "$REVIEW_DIR/discordant_positions.tsv" \
  --evidence "$REVIEW_DIR/discordant_evidence.tsv" \
  --paf results/projection_inputs/MB3918_to_MB10129.paf \
  --gubbins-gff ../archive/aim2/projection_inputs/HC400_primary_B2_ST1193_like_cluster20_n60_pairs19.gubbins.recombination_predictions_MB10129.gff \
  --output "$REVIEW_DIR/gubbins"
```

Use the matching rows in the table above for MB17374/MB18413. The retained position TSVs can also be used for projection, with `--evidence` omitted when the per-run evidence file is unavailable.

For the internal-lane plot, run `Rscript analysis/make_aim12_genome_gubbins_track_internal_lanes.R /path/to/plot-output` from `aim1_2_validation/`. It uses the retained TSVs, PAFs and archived GFFs and requires `ggplot2`, `dplyr`, `stringr` and `patchwork`. The optional manual regional helper is invoked as `bash analysis/regional_blast.sh NAME CONTIG START END REFERENCE RECURRENT_ASSEMBLY OUTDIR` and needs samtools, BLAST+ and Minimap2.

## Reproducibility differences

- Thesis §5.2.4 reports 1,599/1,599 DviONT-only positions in or near structural breaks for MB17374/MB18413. The retained structural summary and integrated outputs report 1,590/1,599. Both sources report 186/186 for MB10129/MB16388. The origin of the nine-position difference is unresolved.
- The Python projection script merges the GFF intervals into a single union and exports different filenames and columns from the retained overlap tables, which include pair-taxa filtering. Its lifted interval header is `contig/start/end`, while the committed plotting TSVs use `start/end/pair_id`. The complete historical export procedure is absent.
- The internal-lane R plotter does its own mask lift. Its PAF parser does not process strand, and the MB17374 PAF includes reverse-strand rows. Use the strand-aware Python projection for tabulated overlap and identify the R output as a separate visualization.
- The raw FASTQs, outlier reference FASTAs, native VCFs, ONT and Illumina BAMs, raw FreeBayes VCFs, and complete manual-review material required for end-to-end reproduction are absent from the checkout.
