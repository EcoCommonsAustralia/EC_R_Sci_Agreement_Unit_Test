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
- `images/` — Screenshots documenting Maxent.jar configuration settings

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

The Maxent QMD references paths relative to `~/dev/EC_R_1.3.2.2/` for the EcoCommons platform outputs. When running comparisons, ensure the platform output TIF is present at the expected path or update accordingly.

## Housekeeping Rules

- **Always delete `.DS_Store` files** from the project whenever they are found. These macOS metadata files should never be committed. Run `find . -name ".DS_Store" -delete` to clean them up.

## Algorithms Covered

| Algorithm | QMD file | Status |
|-----------|----------|--------|
| Maxent v3.4.4 | `maxent_scientific_test_readme.qmd` | Complete |
| GLM (+ Bioclim, RF) | `sdm_benchmark_test.qmd` | In progress |
