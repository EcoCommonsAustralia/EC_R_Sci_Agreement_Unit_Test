# HSDM reproduction (SRE / FDA / ANN / GBM + GLM / GAM / MARS / CTA)

Our verbatim reproduction of Guisan, Thuiller & Zimmermann's *Habitat Suitability and
Distribution Models* (2017) on the book's *Vulpes vulpes* data. This is the reference
behind the HSDM agreement tests in the EcoCommons R package — see
`../HSDM_reproduction_report.md` for the findings.

The agreement suite now covers **eight** book learners: the four studied in depth here
(**SRE, FDA, ANN, GBM** — the report and figures below), plus the deterministic batch
(**GLM, GAM, MARS, CTA** — book §10.2/10.3/10.4/11.2), each of which reproduces the book
exactly (Pearson 1.000). Benchmarks for all eight are built by
`ecocommons_debug/.../build_hsdm_vulpes_fixtures.R`.

## Contents

| File / dir | What |
|---|---|
| `HSDM_report_SRE_FDA_ANN_GBM.{Rmd,html}` | the reproduction report — verbatim book code, performance, prediction & response-curve figures, and the cross-R-version study |
| `reproduce_FDA_ANN.{R,Rmd,html}` | standalone reproduction of the book's FDA/ANN (+ SRE/GBM), with point & raster projections |
| `docker_sre/` | the cross-version Docker harness — runs the book's SRE/FDA/ANN/GBM under R 3.4.1 (pinned biomod2 3.3-7 / mda 0.4-9 / nnet 7.3-12 / gbm 2.1.3) vs current R, and diffs cell-by-cell |
| `data/` | the small book data subset the scripts need (mammals_and_bioclim_table.csv + bio3/7/11/12 rasters); the full 766 MB book repo is `github.com/vdicolab/hsdm` |
| `*.png` | figures (cross-version agreement, the ANN "leaf", point/raster projections) |

## Where the tests / reader-facing write-up live

- **Runnable tests:** `ecocommons_debug/tests/testthat/test-sdm_projection_agreement.R`
  (+ `helper-sdm_agreement.R`, `build_hsdm_vulpes_fixtures.R`). The fixture generator reads
  this `data/` (via the `HSDM_DATA` env var, defaulting here).
- **Reader-facing:** `notebook-blog/notebooks/sdm_agreement/EC_sdm_agreement.qmd`.
