# Methods: HLA allele typing of the CCLE cell lines

Methods text and the parameter record behind it. The full run finished on 2026-12-10: all 1,431
jobs gave a genotype table (four DNA jobs needed a second attempt after a dropped connection), and
719 cell lines have a typing (RNA for 719, DNA for 712).

## Data source

Sequencing reads were taken from the Cancer Dependency Map (DepMap) Cancer Cell Line Encyclopedia
(CCLE) collection on the AWS Registry of Open Data (`s3://depmap-omics-ccle`, public, no
controlled-access application). The collection's inventory (`metadata/inventory.csv`) was
restricted to the 1,208 cell lines of the CRISPR gene-effect cohort used by Correlate
(DepMap 26Q1). Of these, 719 have an RNA-seq alignment (677 hg19 BAM without index, 37 hg38 BAM,
5 CRAM) and 712 have a DNA alignment with an index (whole-genome or whole-exome, hg38; the smaller
file was used when a cell line has both). Each cell line was typed from RNA and from DNA
separately: 1,431 typing jobs (`jobs_all.json`).

## Read retrieval

Only the reads of the HLA region were downloaded.

- **RNA.** Most RNA files are coordinate-sorted BAMs without an index. The byte range holding
  chr6:29.5-33.5 Mb was located by a binary search over BGZF blocks using HTTP range requests, and
  only that range was downloaded (150 to 220 MB of a 10 to 20 GB file; `rna_slice.py`). Primary
  alignments in the region were written out as paired FASTQ. Reads left unmapped by the aligner
  were not used.
- **DNA.** Reads were retrieved through the published index with samtools: chr6:29.6-33.3 Mb, the
  seven MHC alternate-haplotype contigs (chr6_GL000250v2_alt to chr6_GL000256v2_alt) and all
  `HLA-*` contigs of the hg38 reference (533 regions, `regions.txt`; about 80 MB per whole-genome
  file). CRAM files were decoded against reference sequences fetched by MD5 from the ENA reference
  registry.

## Genotyping

Alleles were called with T1K (Song L et al. Efficient and accurate KIR and HLA genotyping with
massively parallel sequencing data. Genome Res 2023;33:923-931; commit `9f09f4d`), against the
IPD-IMGT/HLA database release 3.66.0 (Barker DJ et al. Nucleic Acids Res 2023;51:D1053-D1060),
converted with `t1k-build.pl` into the RNA (exon) and DNA (gene) reference sets shipped in
`hlaidx/`. HLA reads were first selected with T1K's `fastq-extractor` (alignment similarity 0.97
for DNA, default for RNA). At most 80,000 read pairs, drawn at random with a fixed seed, were
passed to the genotyper (`--preset hla` for RNA, `--preset hla-wgs` for DNA). The T1K genotype
table of every job is kept (`results/<model>_<rna|dna>.tsv`): up to two alleles per gene, each
with an abundance and a quality score from 0 to 60.

Calls are reported at two-field resolution (for example A\*02:01). An allele call is kept at
quality 10 or higher; a gene with a single call is reported as one allele observed, which covers
both homozygosity and loss of one haplotype. The RNA and DNA calls of a cell line are both kept in the data file.
The app lists the DNA call of a gene as the genotype when there is one and the RNA call otherwise,
and marks a gene where the two differ; no merged call is made.

## Validation

**Pilot against published typings.** Before the full run, four cell lines were typed on a laptop
(Raji, L-428, OCI-LY-19, U-87 MG; seven typing runs) and compared, at two-field resolution, with
the HLA typings collected in Cellosaurus (Bairoch A. J Biomol Tech 2018;29:25-38), which for
these cell lines come from Boegel S et al. (Oncoimmunology 2014;3:e954893), Scholtalbers J et al.
(Genome Med 2015;7:118), cell bank records and IPD-IMGT/HLA. A gene counted as matching when our
allele set equaled that of at least one published source. 45 of 48 gene comparisons matched
(HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1). The three differences:

| Cell line | Gene | Ours | Published | Comment |
|---|---|---|---|---|
| U-87 MG (DNA) | HLA-A | 02:01 + 02:783 (quality 6) | 02:01 | removed by the quality cutoff |
| U-87 MG (DNA) | DRB1 | 15:01 | 15:01, 13:07 (one source) | every other typed gene of this cell line is homozygous |
| L-428 (RNA) | HLA-B | 35:578 | 35:03 | DNA typing of the same cell line gives 35:03 |

**Control jobs in the full run.** The cloud run starts with four jobs whose answer is known from
the pilot (`jobs_verify.json`, `expected_verify.json`) and continues only if all eight genes of
all four reproduce (`verify.py`).

**Full comparison with published typings.** 578 of the 719 typed cell lines have a published
typing in Cellosaurus. Per gene, our allele set was compared at two-field resolution with every
published source for that cell line and the best outcome kept: identical; compatible (one set
contains the other, that is one side reports one allele and the other two); or conflicting (an
allele on one side that the other does not have).

DNA calls:

| Gene | Compared | Identical | Compatible | Conflicting |
|---|---|---|---|---|
| HLA-A | 570 | 491 (86%) | 50 (9%) | 29 (5%) |
| HLA-B | 569 | 439 (77%) | 55 (10%) | 75 (13%) |
| HLA-C | 568 | 442 (78%) | 74 (13%) | 52 (9%) |
| HLA-DRB1 | 254 | 109 (43%) | 31 (12%) | 114 (45%) |
| HLA-DQA1 | 171 | 47 (27%) | 21 (12%) | 103 (60%) |
| HLA-DQB1 | 227 | 105 (46%) | 42 (19%) | 80 (35%) |
| HLA-DPA1 | 26 | 26 (100%) | 0 (0%) | 0 (0%) |
| HLA-DPB1 | 79 | 70 (89%) | 5 (6%) | 4 (5%) |

RNA calls:

| Gene | Compared | Identical | Compatible | Conflicting |
|---|---|---|---|---|
| HLA-A | 565 | 502 (89%) | 38 (7%) | 25 (4%) |
| HLA-B | 496 | 301 (61%) | 106 (21%) | 89 (18%) |
| HLA-C | 559 | 367 (66%) | 150 (27%) | 42 (8%) |
| HLA-DRB1 | 147 | 73 (50%) | 49 (33%) | 25 (17%) |
| HLA-DQA1 | 64 | 33 (52%) | 11 (17%) | 20 (31%) |
| HLA-DQB1 | 128 | 61 (48%) | 37 (29%) | 30 (23%) |
| HLA-DPA1 | 26 | 23 (88%) | 2 (8%) | 1 (4%) |
| HLA-DPB1 | 48 | 36 (75%) | 11 (23%) | 1 (2%) |

The agreement is lower than in the four-cell-line pilot. Three observations qualify it:

- *The published source matters.* Most published typings (for 588 cell lines) come from one
  RNA-seq study (Scholtalbers J et al. 2015). For class I, the DNA calls conflict with that study
  in 10% of comparisons and with all other sources in 13%. For class II they conflict with that
  study in 61% of 466 comparisons, but with the other sources in 16% of 378.
- *Most conflicts are in the second field.* With alleles reduced to their group (A\*02 instead of
  A\*02:01), the DNA calls conflict with a published typing in 1% (HLA-A), 7% (HLA-B) and 2%
  (HLA-C) of comparisons. A typical case is a rare allele of the right group, such as B\*35:429
  where the published typing has B\*35:01.
- *Our RNA and DNA calls can be compared with each other*, which does not depend on a published
  source (table below).

**RNA against DNA in the same cell line.**

| Gene | Compared | Identical | Compatible | Conflicting |
|---|---|---|---|---|
| HLA-A | 699 | 610 (87%) | 77 (11%) | 12 (2%) |
| HLA-B | 617 | 409 (66%) | 125 (20%) | 83 (13%) |
| HLA-C | 689 | 493 (72%) | 173 (25%) | 23 (3%) |
| HLA-DRB1 | 348 | 192 (55%) | 132 (38%) | 24 (7%) |
| HLA-DQA1 | 154 | 81 (53%) | 54 (35%) | 19 (12%) |
| HLA-DQB1 | 282 | 114 (40%) | 145 (51%) | 23 (8%) |
| HLA-DPA1 | 382 | 297 (78%) | 61 (16%) | 24 (6%) |
| HLA-DPB1 | 277 | 187 (68%) | 68 (25%) | 22 (8%) |

Compatible here mostly means RNA shows one of the two alleles found in DNA, as expected when one
allele is not transcribed. At allele-group level the two conflict in 0% (HLA-A), 3% (HLA-B), 0%
(HLA-C), 4% (DRB1), 4% (DQA1), 1% (DQB1), 3% (DPA1) and 8% (DPB1) of comparisons.

**How to read a call.** The allele group is reliable. The second field is uncertain in roughly
one gene call in ten, most often for HLA-B, and should be confirmed before an experiment depends
on it.

## Limitations

- Coverage: about 720 of the 1,208 cell lines have read data in the public collection; the
  others cannot be typed this way.
- RNA typing sees only transcribed alleles. Most cancer cell lines do not express class II, so
  class II alleles from RNA are informative only where HLA-DR/DQ/DP are expressed; DNA typing does
  not have this limit.
- Reads the aligner left unmapped were not used. In the pilot the region reads alone reproduced
  the published types, but alleles far from the reference could lose reads this way in the older
  hg19 TopHat alignments.
- A single allele at a gene does not distinguish homozygosity from loss of heterozygosity. HLA
  copy number is reported separately in the app.
- Among alleles that differ only outside the sequenced or expressed part of the gene, the
  genotyper can pick a rare one (the L-428 case above).

## Reproducibility

Everything needed to repeat the run is in `scripts/hla_aws/`: the job list, the region list, the
allele reference, the run script (`hla_run.py`), the setup script that pins the T1K commit
(`setup_and_run.sh`) and the control answers. The run is resumable and keeps one log line per job
(`results/log.jsonl`).
