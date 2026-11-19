# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Purpose

This repository stores documentation and reference data for scientific agreement unit tests of Species Distribution Model (SDM) algorithms on the [EcoCommons Platform](https://www.ecocommons.org.au/). The goal is to cross-validate EcoCommons platform SDM outputs against known reference implementations to verify scientific correctness.

## Repository Structure

- `*.qmd` — Quarto markdown documents containing R code and narrative for each algorithm test
- `algo_scientific_check_test/` — Reference test data and benchmark outputs
  - `maxent_tutorial-data_3_4_4/` — Maxent v3.4.4 tutorial data (Bradypus variegatus species)
    - `layers/` — Environmental raster layers (.asc and .tif formats)
    - `outputs/` — Benchmark predictions (`bradypus_variegatus_avg.tif`, `bradypus_variegatus_stddev.tif`) and EcoCommons platform outputs for comparison
  - `benchmark_predictions/` — Benchmark rasters for Bioclim, GLM, RF, GBM, Maxent and the five geographic models
- `generate_geographic_benchmarks.R` — Ch. 13 geographic-model benchmarks (reproduces the book's AUC/cor to 7 decimals; needs `RNGkind(sample.kind = "Rounding")`)
- `valavi_nsw14/`, `hsdm_repro/` — Valavi et al. (2021) and Guisan et al. (2017) reproductions (scripts and reports). `hsdm_repro/data/` is read by `ecocommons_debug`'s `build_hsdm_vulpes_fixtures.R`
- `images/` — Screenshots documenting Maxent.jar configuration settings

The runnable agreement tests (24) live in `~/dev/EcoCommons-Platform/ecocommons_debug/tests/testthat/test-sdm_projection_agreement.R`; run them in the CI image `ec-rpkg-ci-test-env:1.2.0` (biomod2 4.2.2).

## Rendering Documents

```bash
quarto render sdm_benchmark_test.qmd
quarto render maxent_scientific_test_readme.qmd
```

## Key R Libraries

- `terra` — Raster geospatial data (primary)
- `dismo` — Species distribution modeling utilities and example data
- `raster` — Legacy raster support (used in GLM QMD)
- `randomForest` — RF modeling
- `tidyterra` + `ggplot2` — Visualization

## Architecture

Each algorithm test follows the same pattern:
1. **Species data**: Bradypus variegatus occurrence points (from `dismo` package example data)
2. **Environmental layers**: Bioclimatic variables (bio1–bio17), climate normals, elevation, ecoregion (`ecoreg` is the only categorical variable)
3. **Benchmark generation**: Run the reference algorithm (e.g., Maxent.jar v3.4.4 with cloglog output, auto features) and save the prediction raster
4. **Comparison**: Use `EC_compare_rasters()` (defined in `maxent_scientific_test_readme.qmd`) to compare benchmark vs. EcoCommons platform output

### `EC_compare_rasters()` function

Compares two raster files and returns:
- Continuous metrics: Pearson/Spearman correlation, RMSE, MAE
- Optional binary metrics (at a threshold): sensitivity, specificity, TSS

### File paths in QMDs

QMD paths are relative to the repository root. The Maxent QMD reads the benchmark and the EcoCommons platform output from `algo_scientific_check_test/maxent_tutorial-data_3_4_4/outputs/`.

## Housekeeping Rules

- **Always delete `.DS_Store` files** from the project whenever they are found. These macOS metadata files should never be committed. Run `find . -name ".DS_Store" -delete` to clean them up.
- **Never commit large or re-downloadable data.** `.gitignore` excludes the Valavi paper data (`**/Roozbeh_Valavi_2021/`), generated `.tif` outside `algo_scientific_check_test/`, `brt_compare/`, the HSDM Docker R libraries and Quarto `*_files/` folders. Check `git status` before `git add .`.

## Algorithms Covered

| Algorithm | Where | Status |
|-----------|-------|--------|
| Maxent v3.4.4 | `maxent_scientific_test_readme.qmd` | Complete |
| Bioclim, GLM, RF, GBM | `sdm_benchmark_test.qmd` | Complete |
| CTA (Edwards et al. 2006) | `sdm_benchmark_test_CTA.qmd` | Draft: some input data simulated; EcoCommons run and comparison planned (CTA itself is covered by the HSDM test) |
| geoDist, convHull, circles, geoIDW, voronoiHull | `generate_geographic_benchmarks.R` | Complete; voronoiHull uses our own 100-point sample (book's can't be replicated) |
| nsw14 GLM/GAM/MARS/RF/BRT/MaxEnt | `valavi_nsw14/` | Complete (Valavi et al. 2021) |
| HSDM *Vulpes* SRE/FDA/ANN/GBM/GLM/GAM/MARS/CTA | `hsdm_repro/` | Complete (Guisan et al. 2017) |
