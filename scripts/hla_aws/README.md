# HLA typing of the cell lines: cloud run

Types HLA class I and class II alleles for every CRISPR-cohort cell line that has a public read file in
`s3://depmap-omics-ccle`: RNA for 719 cell lines, DNA (WGS or WES) for 712, 1,431 jobs in `jobs_all.json`.
Typing program: T1K (github.com/mourisl/T1K, commit pinned in `setup_and_run.sh`), allele reference
IPD-IMGT/HLA as downloaded 2026-12-08 (shipped gzipped in `hlaidx/`).

## How a job works

Only the reads of the HLA region are downloaded (hg19/hg38 chr6:29.5-33.5 Mb; for DNA also the MHC alt
contigs and the HLA-* contigs, `regions.txt`).

- RNA: the BAMs have no index, so `rna_slice.py` binary-searches the BGZF blocks for the region
  (about 150-220 MB of a 10-20 GB file).
- DNA: `samtools view` with the published index (about 80 MB).

T1K then pulls the HLA reads, at most 80,000 pairs go to the genotyper, and the genotype table is kept in
`results/<model>_<kind>.tsv`. Downloads are deleted. `results/log.jsonl` has one line per finished job.

## Pilot on the laptop (2026-12-08)

Raji, L-428, OCI-LY-19 and U-87 MG, compared with the Cellosaurus typings at two-field level: 45 of 48
gene comparisons matched. The three differences: a second HLA-A allele at quality 6 in U-87 MG (calls
below quality 10 are to be dropped), DRB1*13:07 published for U-87 MG by one source but not found (every
other locus of that cell line is homozygous), and HLA-B*35:578 from RNA in L-428 where DNA and the
published record say B*35:03.

## Steps

1. Launch an instance in **us-east-1**: Ubuntu 24.04, `m6i.4xlarge`, 60 GB disk.
2. Copy this folder and connect:
   ```
   scp -i KEY.pem -r hla_aws ubuntu@INSTANCE:~/
   ssh -i KEY.pem ubuntu@INSTANCE
   ```
3. Run inside tmux; `auto` runs four jobs with known answers first and continues only if they match:
   ```
   tmux new -s hla
   cd hla_aws && bash setup_and_run.sh auto
   # detach: Ctrl-b then d     status: bash status.sh     reattach: tmux attach -t hla
   ```
4. Bring back the results and **terminate the instance**:
   ```
   scp -i KEY.pem ubuntu@INSTANCE:~/hla_aws/hla_results.tar.gz .
   ```

Resumable: starting `full` again skips finished jobs and retries failed ones.
