# Methods: viral RNA in the CCLE cell lines

Methods text and the parameter record behind it. Numbers marked **[pending]** are filled in when
the full-depth run has completed.

## Data source

RNA-seq alignments were taken from the Cancer Dependency Map (DepMap) Cancer Cell Line
Encyclopedia (CCLE) collection on the AWS Registry of Open Data (`s3://depmap-omics-ccle`, public;
Ghandi M et al. Nature 2019;569:503-508). Of the 1,208 cell lines of the CRISPR gene-effect cohort
used by Correlate (DepMap 26Q1), 719 have a public RNA-seq alignment: 678 aligned to hg19
(TopHat 1.4.1 with Picard MarkDuplicates) and 41 to hg38 (STAR). The other 489 cell lines are
reported as not measured.

## Reads examined

The alignment files are coordinate-sorted and end with the read pairs in which neither mate
mapped to the human genome (9 to 15% of a file in the four files inspected). The start of that
block was located by a binary search over BGZF blocks using HTTP range requests, so that only the
block itself is downloaded (`virus_scan.py`).

- **Sampled screen (the data in the app since v.91.65).** The last 25 MB of each file were read,
  about 330,000 unmapped reads per cell line. This finds strongly expressed viruses; a weak signal
  can be missed.
- **Full-depth screen.** Every read of the unmapped block, about 1.2 TB over all files.
  **[pending]**

Unmapped reads whose mate mapped are stored among the mapped reads and were not examined; some
reads spanning a virus integration site are among them.

## Reference genomes

Eighteen genomes from NCBI RefSeq (O'Leary NA et al. Nucleic Acids Res 2016;44:D733-D745;
accessions in `references.json`): Epstein-Barr virus, Kaposi sarcoma herpesvirus, herpes simplex
virus 1, cytomegalovirus, hepatitis B virus, hepatitis C virus, HTLV-1, HIV-1, human
papillomavirus 16, 18 and 45, Merkel cell polyomavirus, BK polyomavirus, SV40, human
adenovirus 5, XMRV, Moloney murine leukemia virus, and *Mycoplasma hyorhinis*.

For hepatitis B virus the sampled screen used the genotype D reference only (NC_003977.2). Because
exact 25-mer matching tolerates little divergence, genomes of genotype A (X02763.1), B (D00329.1)
and C (X04615.1) were added for the full-depth screen. They are indexed as the same virus, with
positions scaled onto the genotype D genome. In the control cell line PLC/PRF/5 this raised the
hepatitis B reads in the 25 MB sample from 848 to 1,277 and the genome breadth from 0.44 to 0.86.

## Matching

Every reference, on both strands, was cut into 25-mers. Low-complexity 25-mers (one base making up
80% or more, or a repeat of period 2 or 3) were removed, and a 25-mer present in two different
references (for example XMRV and Moloney MLV) was assigned to neither. Each read was sampled at
every fourth position and its 25-mers looked up by exact match. A read was counted for a virus
when two or more of its 25-mers belonged to that virus.

Per cell line and virus the scan records:

- **reads**, and reads per million unmapped reads examined (RPM);
- **breadth**: the share of 50 equal bins of the genome touched by matching 25-mers. An infection
  covers the genome; a plasmid-vector fragment (SV40 promoter, MLV LTR) or a conserved stretch
  shared with the host or another organism covers one or a few bins;
- the position of each counted read in 50-base bins, used for the gene-level estimates below.

## Calls

A virus is called **detected** with at least 5 reads, at least 10 RPM and breadth of 0.2 or more.
Detections are graded by RPM: strong (1,000 or more), moderate (300 or more) and low. The grades
come from the sampled screen: established infections lie far above 1,000 RPM (22Rv1, XMRV: about
350,000), while cell lines sequenced alongside a strong producer show a continuous haze of 10 to
250 RPM of the same virus, consistent with carry-over between libraries on a sequencing run. A low
detection is therefore not evidence of infection by itself.

## Gene-level estimates

For detected viruses, reads were assigned to the annotated genes of the reference (NCBI feature
tables, `fetch_features.py`) by position. An approximate TPM per viral gene was derived as the
gene's share of the unmapped reads examined, times the unmapped share of the file (in bytes),
times 10^6, scaled by 2,000 / gene length, taking 2 kb as the average length of an expressed
transcript. The estimate is approximate, within about twofold, and overlapping viral genes share
reads.

## Validation

**Controls.** Five cell lines are scanned before any larger run (`verify_controls.py`): Raji and
NAMALWA (Epstein-Barr virus), PLC/PRF/5 (hepatitis B virus) and MJ (HTLV-1) must be detected, and
RT4 must be negative for those three. In the sampled screen: Raji 309 reads (breadth 0.52),
NAMALWA 138 (0.28), PLC/PRF/5 848 (0.44), MJ 37,079 (1.00), RT4 none.

**Agreement with Cellosaurus virus records** (Bairoch A. J Biomol Tech 2018;29:25-38), sampled
screen: all 8 cell lines recorded as Epstein-Barr virus transformed were detected; HTLV-1 was
strong in MJ and C8166; HPV16 was strong in SiHa; hepatitis B virus was detected in 4 of 11
recorded cell lines with the genotype D reference. XMRV was strong in 18 cell lines, among them
the known producers 22Rv1 and VCaP, while PC-3, DU 145 and LNCaP had 0 to 6 reads. Gene-level
patterns were as expected for known biology: E6/E7 high and L1/L2 near zero in SiHa, and
latency genes (EBNA, LMP-1) leading in Epstein-Barr virus positive lines.

## Limitations

- 719 of 1,208 cell lines have data.
- The libraries are polyA-selected. A latent virus can produce little polyadenylated RNA, and
  bacterial RNA is not polyadenylated, so absence of reads is weak evidence of absence, in
  particular for mycoplasma.
- Only the viruses in the panel can be found; other papillomavirus types, for example, are not
  detected.
- Exact 25-mer matching misses divergent strains and genotypes that are not in the panel.
- Low-level detections of a virus that is abundant in another library of the same sequencing run
  are likely carry-over.

## Reproducibility

Code, reference list and the per-cell-line counts are in `scripts/virus_aws/`. The scan uses only
Python with numpy; `setup_and_run.sh auto` runs the controls and continues only if they pass.
`build_web_data.py` turns the counts into `web_data/virus_rna.json`.
