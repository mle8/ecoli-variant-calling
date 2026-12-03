# MB9081 simulation reference

The [final thesis](../../Thesis_Manuscript_MinhLe_Final.docx) identifies the complete chromosome of *Escherichia coli* isolate **MB9081** as the reference selected before donor selection. The 40 donor genomes were selected by ANI relative to this reference.

| Identifier | Value and source |
| --- | --- |
| Study isolate | MB9081, as named in the thesis |
| Repository FASTA | [`MB9081.fna`](MB9081.fna) |
| Chromosome RefSeq | `NZ_CP103540.1`, as recorded in the FASTA header |
| FASTA source label | NCBI RefSeq header, `Escherichia coli strain 5264 chromosome, complete genome` |
| BioSample | `SAMN28174088`, reported in the thesis |
| SRA sample | `SRS12965117`, reported in the thesis |

The repository FASTA uses the public strain label **5264** while the thesis uses **MB9081**. The checkout contains no separate accession crosswalk or download manifest. The SRA identifier above is a sample accession.

The workflow compares each donor to the reference, applies the resulting forward truth variants to produce a donor-like simulation template, and maps the simulated reads back to the original chromosome. The evaluation compares query variants against the introduced variants in the forward truth VCF.
