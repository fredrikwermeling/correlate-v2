# How V1 is built from V2

This repository (V2, the extended version) is the single source. V1, published at
[correlate.cmm.se](https://correlate.cmm.se), is derived from it by `scripts/build_v1.py`.
Never edit V1 by hand: run the build (or `scripts/release.sh`, which runs it) and commit the result
in the V1 repository.

`app.js` and the data files are copied unchanged. Only `index.html` differs: the build removes the
blocks listed below, and `app.js` works without them.

## What V1 leaves out

| Left out of V1 | Why | How |
|---|---|---|
| Gene set heatmap (Options, Other, and every Heatmap button) | Niche; kept to V2 | `#heatmapModal` and its buttons are removed; `_hasHeatmap()` in `app.js` hides the rest |
| Threshold scan (Options, Other) | Niche; kept to V2 | `#cutoffModal` and its button are removed |
| The "Correlate on: gene effect / mRNA" choice | V1 always correlates on gene effect | `#basisParams` is replaced by a line that says so |
| Version badge and changelog | V1 is deployed by work IT at its own pace | removed |
| "extended version" tagline, the name "Correlate V2" | V1 is named plain "Correlate" | replaced |
| Usage trace (`trace.js`) | Development aid | script tag removed, file not copied |

Everything else is the same in both, including PCA / UMAP, gates, Mutation analysis, the Cell Line
Browser and the Gene Browser.

`python3 scripts/build_v1.py --check` reports what would be removed without writing anything.

## Notes for changes

- A block that should stay out of V1 gets an id and an entry in `REMOVE_DIVS`, `REMOVE_LINES` or
  `REMOVE_SPANS` in `build_v1.py`. Code in `app.js` that touches it must tolerate the missing
  markup (`?.`), since a handler whose element is gone would otherwise fail on load.
- `app.js` must not hardcode the V2 name or address; it reads them from the page
  (`_methodsMeta()`).
- A new file in `web_data/` is copied to V1 by the build when it is missing or changed there.
- The version is written in three places in `index.html` (badge, the `app.js?v=` cache-bust and
  the changelog). `scripts/release.sh` checks them before pushing.
