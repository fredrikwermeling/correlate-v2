# Scripts

What builds the data in `web_data/`, and the helpers used for a release. The large DepMap source
tables are not in the repository; each script names the file it reads at its top.

## Release

| Script | What it does |
|---|---|
| `release.sh` | Checks, commits and pushes a version, then rebuilds and pushes V1 |
| `precheck.sh` | The checks run before every push: syntax, data version, statistics, lint |
| `stat_check.js` | Compares the app's statistics code with reference values from scipy |
| `data_version.py` | Keeps the data-version stamp in `index.html` in step with `web_data/` |
| `bump.py` | Writes a new version into `index.html` (badge, cache-bust, changelog) |
| `build_v1.py` | Derives V1 (correlate.cmm.se) from this repository; see [docs/V1_BUILD.md](../docs/V1_BUILD.md) |
| `deploy/v1.htaccess` | Cache policy for the V1 server |
| `eslint_check.json` | Lint settings used by `precheck.sh` |

## Analyses of raw sequencing reads

Each folder has its own README, a METHODS page, the run scripts and the validation.

| Folder | Result |
|---|---|
| `hla_aws/` | HLA class I and II types per cell line: `web_data/hla_types.json` |
| `virus_aws/` | Viral RNA per cell line: `web_data/virus_rna.json` |
| `te_aws/` | Retroelement transcription per cell line: `web_data/retroelements.json` |

## Core matrices

| Script | Builds | From |
|---|---|---|
| `build_26q1_core.py` | gene effect, expression and metadata for the release | DepMap 26Q1 |
| `process_cn_matrix.py` | `cn.bin.gz`, `cn_metadata.json` | DepMap OmicsCNGene |
| `repack_matrices.py`, `matrix_io.py` | packing and reading of the compressed matrices | |
| `regenerate_gene_effects.py`, `regenerate_expression.py` | earlier one-off rebuilds of the two matrices, kept for the record | |

## Mutations, fusions and copy number

| Script | Builds | From |
|---|---|---|
| `build_hotspot_mutations.py` | `mutations.json` | DepMap hotspot mutation matrix |
| `process_damaging_mutations.py` | `damaging_mutations.json` | DepMap damaging mutation matrix |
| `build_functional_loss.py` | `functional_loss.json` | validated tumor-suppressor loss set |
| `build_rare_events.py` | `rare_events.json` | mutations and fusions seen in 1 or 2 cell lines |
| `process_translocations.py` | `translocations.json` | DepMap OmicsFusionFiltered |
| `build_validated_fusions.py` | `validated_fusions.json` | curated fusion set |
| `process_clinical_fusions.py` | `clinical_fusions.json` | `clinical_fusions_anchor.json` plus expression and dependency evidence |
| `process_clinical_cn.py` | `clinical_cn.json` | DepMap OmicsCNGeneWGS and `clinical_cn_anchor.json` |
| `process_hla_cn.py` | `hla_cn.json` | DepMap OmicsCNGeneWGS |
| `build_cn_artefact.py` | `cn_artefact.json` | how strongly each gene's CRISPR score follows its own copy number |

## Cell line records

| Script | Builds | From |
|---|---|---|
| `enrich_cellline_metadata.py` | `cellLineMetadata.json` | DepMap Model table |
| `build_culture_media.py` | culture medium in `cellLineMetadata.json` | DepMap Model table |
| `build_p53_function.py` | TP53 function check in `cellLineMetadata.json` | gene effect and expression |
| `impute_sex.py` | sex from Y-chromosome genes and XIST | DepMap expression |
| `extract_str_profiles.py` | STR profiles | Cellosaurus |
| `build_virus_status.py` | `virus_status.json` | Cellosaurus |
| `build_derivative_lines.py` | `derivative_lines.json` | cell lines derived from another in the panel |
| `build_transcriptome_identity.py` | `transcriptome_identity.json` | whole-transcriptome identity check |
| `build_cellline_usage.py` | `cellline_usage.json` | literature use and cell bank availability |
| `generate_growth_rate.py` | `growth_rate.json` | DepMap CRISPR-inferred growth rate |
| `process_inferred_subtypes.py` | `inferred_subtypes.json` | DepMap inferred molecular subtypes |
| `process_global_signatures.py` | `global_signatures.json` | DepMap global signatures |
| `process_lehmann_tnbc.py` | `lehmann_tnbc.json` | `lehmann_tnbc_anchor.json` |
| `process_drug_response.py` | `drug_response.json` | PRISM Repurposing secondary screen |

## Genes

| Script | Builds | From |
|---|---|---|
| `build_synonyms.py` | `synonyms.json` | NCBI Gene and HGNC |
| `build_proteins.py` | `proteins.json`, UniProt IDs in `synonyms.json` (run after `build_synonyms.py`) | UniProt |
| `build_library_genes.py` | `library_genes.json` | Green Listed CRISPR libraries |
| `build_gene_classes.py` | `gene_classes.json` | Green Listed curated gene lists |
| `build_common_essentials.py` | `common_essentials.json` | DepMap common essentials |
| `build_complexes.py` | `complexes.json` | EBI Complex Portal and Reactome |
| `process_corum.py` | `corum_partners.json` | CORUM |
| `process_reactome.py` | `reactome_partners.json` | Reactome |
| `build_cytobands.py` | `cytobands.json` | GRCh38 chromosome bands |

## Other apps

| Script | What it does |
|---|---|
| `build_greenlisted_cellline_meta.py`, `build_greenlisted_global_signatures.py` | rebuild two data files used by Green Listed |
| `build_coexpress.py`, `build_coexpress_data.py` | derive the CoExpress app from the V1 build |
