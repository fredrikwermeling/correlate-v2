# Correlate

A web app for exploring CRISPR knockout screens of more than 1,100 human cancer cell lines
([DepMap](https://depmap.org/portal/)), together with mRNA expression, mutations, fusions and copy
number for the same cell lines. It runs in the browser, with nothing to install.

| | Address | |
|---|---|---|
| **Correlate** | [correlate.cmm.se](https://correlate.cmm.se) | the standard version |
| **Correlate V2** | [fredrikwermeling.github.io/correlate-v2](https://fredrikwermeling.github.io/correlate-v2/) | the extended version, built from this repository |

Part of the [Green Listed](https://greenlisted.cmm.se) tool family from the
[Wermeling Lab](https://wermelinglab.com), Karolinska Institutet.
Short videos: [YouTube playlist](https://www.youtube.com/playlist?list=PLMi32HfIxGaM).

## What it does

- **Gene set analysis.** Paste a gene list (screen hits, a pathway, a complex) and see how the
  genes connect: pairwise correlations of knockout fitness drawn as an interactive network, with
  clusters, statistics and a scatter plot for every pair. *Expand my set* finds correlated genes
  outside the list.
- **Cell Line Browser.** Find cell lines with the features a project needs: filter by tissue,
  disease, mutations, fusions, copy number, expression, dependency, HLA type and more, and read
  each cell line's Wiki page.
- **Gene Browser.** One gene in, a page out: dependency, expression, mutations, copy number, gene
  structure and sequence, drugs and related genes.
- **Mutation analysis.** Split the cell lines by an alteration and compare gene effect or
  expression between the groups.
- **Export.** Every view exports its figure and data, writes its own **Methods** text, and has an
  **Export for AI** that packages data and settings into one file an AI assistant can analyze.

The *Tour of the app* link on the start page shows each view with screenshots.

## Methods

**[METHODS.md](METHODS.md)** describes the data sources, the statistics, and the three analyses
computed for Correlate from raw sequencing reads:

| | Full methods |
|---|---|
| HLA typing of the cell lines | [scripts/hla_aws/METHODS.md](scripts/hla_aws/METHODS.md) |
| Viral RNA in the cell lines | [scripts/virus_aws/METHODS.md](scripts/virus_aws/METHODS.md) |
| Retroelement transcription | [scripts/te_aws/METHODS.md](scripts/te_aws/METHODS.md) |

In the app, the **Methods** button in every view writes the methods for exactly what is on screen.

## Data

DepMap Public 26Q1 (Broad Institute), with additions from Cellosaurus, PRISM, Reactome, CORUM,
UniProt, NCBI and HGNC; see [METHODS.md](METHODS.md). If you use the app, please
[acknowledge DepMap](https://depmap.org/portal/data_page/?tab=overview#how-to-cite).

## What is in this repository

| | |
|---|---|
| `index.html` | the page: layout, styles and the changelog |
| `app.js` | the application |
| `tour.js`, `tour_img/` | the Tour of the app |
| `stats.js` | anonymous page-view counter (no cookies, no stored IP addresses) |
| `trace.js` | optional usage trace for development, off unless switched on |
| `web_data/` | the data the app loads |
| `scripts/` | the scripts that build `web_data/` from the sources, and the release helpers: [scripts/README.md](scripts/README.md) |
| `METHODS.md` | methods |
| `docs/` | notes for development, such as [how V1 is built from V2](docs/V1_BUILD.md) |
| `to do` | the working to-do list |

## Run it locally

```
python3 -m http.server 8000
```

Then open `http://localhost:8000`. No build step is needed.

## Versions

The version is shown beside the links under the logo; clicking it opens the changelog.
`scripts/release.sh` checks, commits and publishes a version, and rebuilds the standard version
(V1) from it.

## License

MIT, see [LICENSE](LICENSE). The data belongs to its sources and is used under their terms.
