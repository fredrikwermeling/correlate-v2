# Methods

How the numbers in Correlate are produced, and where the code for each is.

- **In the app:** every view has a **Methods** button beside its export buttons. It writes the
  methods for exactly what is on screen (data, filters, statistics and settings), as a paragraph
  for a materials and methods section and as a plain-language walk-through. Use that text when you
  report a result from the app.
- **This page:** the data sources, the statistics in general terms, and the three analyses that
  were computed for Correlate from raw sequencing reads.
- **Per data file:** [scripts/README.md](scripts/README.md) lists the script that builds each file
  in `web_data/` and the source it reads.

## Data

All processed data comes from the [DepMap](https://depmap.org/portal/) Public 26Q1 release
(Broad Institute), for the 1,208 cell lines with a CRISPR screen:

- **Gene effect:** CRISPR knockout scores (Chronos) for 18,531 genes.
- **mRNA expression:** log2(TPM+1), protein-coding genes.
- **Copy number**, **hotspot and damaging mutations**, **fusions**, **inferred molecular subtypes**
  and **global signatures:** the corresponding DepMap Omics tables.
- **Drug response:** PRISM Repurposing secondary screen (AUC).
- **Cell line records:** DepMap Model table, with STR profiles and virus-transformation records
  from [Cellosaurus](https://www.cellosaurus.org/).
- **Gene names:** synonyms from NCBI Gene and HGNC, protein identifiers from UniProt.
- **Pathways and complexes:** Reactome, CORUM and the EBI Complex Portal.

If you use the app, please [acknowledge DepMap](https://depmap.org/portal/data_page/?tab=overview#how-to-cite).

## Statistics

- **Gene-gene correlation:** Pearson correlation of two genes' values across the cell lines that
  have both, with the slope of the regression line. A pair is drawn in the network when the
  correlation, the slope and the number of cell lines pass the cut-offs set on the page.
- **Group comparisons** (for example mutated against wild-type, or one cancer type against the
  rest): Welch's t-test.
- **Comparing two correlations** (for example one tissue against the others): Fisher z-transformation.
- **Many genes tested at once** (genome-wide comparisons between two groups of cell lines):
  Welch's t-test or the Mann-Whitney U test per gene, with Benjamini-Hochberg adjusted q-values.
- **Checked against scipy:** `scripts/stat_check.js` runs the app's own statistics code against
  reference values on every release.

The Methods button in each view gives the exact test, group sizes and corrections used there.

## Analyses of the raw sequencing reads

Three layers were computed for Correlate directly from the public sequencing reads of the Cancer
Cell Line Encyclopedia (DepMap CCLE collection, AWS Registry of Open Data, `s3://depmap-omics-ccle`;
Ghandi M et al. Nature 2019;569:503-508). Each has a full methods page and its code in this
repository.

| Layer | Question | Reads used | Cell lines | Status | Methods | Code |
|---|---|---|---|---|---|---|
| Retroelement signal | How much RNA do full-length LINE-1, HERV-K and SVA elements produce? | RNA-seq, mapped reads over 750 intergenic elements | 669 | in the app | [METHODS](scripts/te_aws/METHODS.md) | [scripts/te_aws](scripts/te_aws/) |
| Viral RNA | Does the cell line contain RNA of a virus (or mycoplasma)? | RNA-seq, reads that did not map to the human genome | 719 | in the app, every unmapped read checked | [METHODS](scripts/virus_aws/METHODS.md) | [scripts/virus_aws](scripts/virus_aws/) |
| HLA type | Which HLA class I and class II alleles does the cell line carry and express? | RNA-seq and WGS/WES, reads of the HLA region | 719 | in the app | [METHODS](scripts/hla_aws/METHODS.md) | [scripts/hla_aws](scripts/hla_aws/) |

The cell line count is limited by the public collection: of the 1,208 cell lines in Correlate's
CRISPR cohort (DepMap 26Q1), about 720 have read files there. The others are shown as not
measured.

### What the three have in common

- **Public data, no local copies.** The files are 5 to 110 GB each. Every analysis reads only the
  part it needs over HTTP range requests (the unmapped block at the end of a file, the HLA region,
  or one streaming pass) and stores nothing but the result tables.
- **Controls before the full run.** Each pipeline first runs a handful of cell lines with a known
  answer and continues only if they reproduce.
- **Independent check.** Results are compared with an outside source: Cellosaurus virus records,
  published HLA typings, or a second way of counting.
- **Reproducible from this repository.** Each folder holds the list of input files, the reference
  data or the script that fetches it, the run script and the validation script.

### Short methods

**Retroelement transcription.** For 669 cell lines with an hg19 RNA-seq alignment, reads were
counted over 750 full-length LINE-1 (L1HS and the longest L1PA2, at least 5.8 kb), HERV-K
(HERVK-int at least 5 kb, LTR5_Hs at least 0.9 kb) and SVA (SVA_E/F at least 1 kb) elements from
the UCSC RepeatMasker annotation that lie more than 2 kb from any RefSeq gene. Unmapped, secondary,
supplementary and duplicate reads were discarded and only reads with MAPQ of 20 or more were
counted. Counts are given per million mapped reads (CPM), summed per family and in total; an
element is called active above 0.5 CPM. Twenty-five full-length L1HS copies inside genes and five
housekeeping exons were carried along as passenger and library controls.

**Viral RNA.** For 719 cell lines, the block of read pairs that did not map to the human genome
was located in each RNA-seq alignment file and read in full (16.7 billion reads in total). Reads were matched by exact 25-mers, sampled at every fourth
position, against 18 reference genomes (15 human viruses, two murine retroviruses and
*Mycoplasma hyorhinis*); 25-mers of low complexity or shared between references were excluded and
a read counted with two or more matching 25-mers. A virus is called detected with at least 5
reads, at least 20 reads per million unmapped reads and reads over at least 20% of 50 genome
bins, and graded strong, moderate or low at 1,000 and 300 reads per million.

**HLA typing.** For each cell line with read data, the reads of the HLA region (chr6:29.5-33.5 Mb,
for DNA also the MHC alternate contigs and HLA contigs of hg38) were retrieved from the RNA-seq
alignment and from the whole-genome or whole-exome alignment. Alleles were called separately from
RNA and DNA with T1K (Song L et al. Genome Res 2023;33:923-931) against IPD-IMGT/HLA release
3.66.0, from at most 80,000 HLA read pairs per sample, and are reported at two-field resolution.
A rare allele within three coding bases of a common one is reported as the common allele. Calls
were validated against the published typings collected in Cellosaurus.

## How to cite

Cite the Correlate app and this repository, and the data and tools each layer builds on: DepMap
and CCLE for the reads (Ghandi et al. 2019), plus UCSC RepeatMasker for the retroelement panel,
NCBI RefSeq and Cellosaurus for the viral screen, and T1K and IPD-IMGT/HLA for HLA typing.
