# SDM scientific-agreement tests — testthat architecture

This documents how the **scientific-agreement unit tests** are organised inside the
EcoCommons R package (`ecocommons_debug/tests/testthat/`). Each test runs a real
EcoCommons SDM projection and scores it, cell-by-cell, against an **independent
reference benchmark** — the algorithm's own R package, Valavi et al. (2021)'s
`nsw14` benchmark, the `dismo` reference implementations (Hijmans & Elith), or our
verbatim reproduction of Guisan, Thuiller & Zimmermann's HSDM book (2017).

**Where each thing lives (repo separation of concerns):**

| Repo | Role |
|---|---|
| **EC_R_Sci_Agreement_Unit_Test** (this repo) | source of truth — findings, provenance, generators, dashboards, this architecture doc |
| **notebook-blog** (`EC_sdm_agreement.qmd` → html) | reader-facing published narrative (results, figures, methods) |
| **ecocommons_debug** (`tests/testthat/`) | the clean, precise code that runs the tests in the R-package CI |

This file documents the **code structure** in `ecocommons_debug/tests/testthat/`.

## File layout

```
ecocommons_debug/tests/testthat/
├── test-sdm_projection_agreement.R        # the test_that blocks (thin)
├── helper-sdm_agreement.R                 # specs + runners (auto-sourced by testthat)
└── input_files/sdm_projection_agreement/  # fixtures
    ├── <family>_<algo>_sci_agreement.json  # per-test EcoCommons config
    ├── <fixture>_input/                     # occurrence/absence CSVs, env .tif, region json
    │   └── *_benchmark.tif                  # committed reference rasters
    └── generate_*.R / build_*.R             # scripts that (re)generate the benchmarks
```

`helper-sdm_agreement.R` is **auto-sourced by testthat** before the test file, so
the shared machinery below is available without an explicit `source()`.

## The layered pattern: thin test → fat helper → spec → fixtures

**1. Spec list — configuration as data** (in the helper). One entry per test, no logic:

```r
hsdm_specs <- list(
  gbm = list(
    json      = "hsdm_gbm_sci_agreement.json",   # EcoCommons config
    modeller  = "EC_modelling_gbm",              # the EC entry point to call
    uses_mc   = TRUE,                            # needs EC_format_biomod2 (model_compute)?
    pattern   = "^Proj_current.+GBM[.]tif$",     # regex to find the projection output
    benchmark = "hsdm_gbm_benchmark.tif",        # committed reference raster
    metric    = "pearson",                       # "pearson" or "spearman"
    min_cor   = 0.99),                           # pass threshold
  ...)
```

**2. Runner — the shared pipeline** (in the helper). One function per family does all
the work: read JSON → `reset_json_paths_*()` → `EC_build_response/predictor/constraint/
dataset` → (if `uses_mc`) `EC_format_biomod2` → call the `modeller` → find the
`Proj_current…tif` via `pattern` → `EC_compare_rasters(benchmark, proj)` →
return `list(value, pearson, spearman, rmse, ...)`. It `testthat::skip()`s if the
benchmark `.tif` is missing.

**3. Test block — thin assertion** (in the test file). ~5 lines: call runner, assert, log:

```r
test_that("GBM reproduces the HSDM Vulpes book projection", {
  withr::defer(clean_outputs())
  res <- run_hsdm_agreement(hsdm_specs$gbm)
  expect_true(res$value > res$min_cor,
              paste0("gbm ", res$metric, " too low: ", round(res$value, 4)))
  message(sprintf("[gbm_hsdm] %s | pearson=%.3f spearman=%.3f",
                  res$metric, res$pearson, res$spearman))
})
```

## Reference families

The test file is sectioned with `# ──` banners; each family has its own spec list,
runner, and `reset_json_paths_*` helper:

| Family | Spec list | Runner | Reference benchmark |
|---|---|---|---|
| Standalone (Bradypus / Anguilla) | inline in the block | inline | the algorithm's own package |
| **nsw14** (Valavi / NCEAS) | `nsw14_specs` | `run_nsw14_agreement` | Valavi et al. (2021) `.tif` |
| **HSDM Vulpes vulpes** | `hsdm_specs` | `run_hsdm_agreement` (+ `run_hsdm_ann_ensemble_agreement`) | our HSDM-book reproduction |
| **Geographic (spatial-only)** | `geographic_specs` | `run_geographic_agreement` | bare `dismo` call, same inputs |

## What each test exercises (the R-package engine)

The tests run the *actual* EcoCommons modelling code — they are not standalone from
the package. Each test touches, at minimum:

| Role | `ecocommons_debug/R/` files |
|---|---|
| Modeller (per algo) | `EC_modelling_{sre,fda,ann,gbm,glm,gam,rf,mars,maxent,brt,bioclim,geodist,convhull,circles,geoidw,voronoihull}.R` |
| Pipeline builders | `EC_utilities_build_functions.R` (`EC_build_response/predictor/constraint/dataset`) |
| biomod2 format + projection | `EC_format_biomod2.R`, `EC_utilities_algorithms.R` (`project_model_current`, `EC_options_algorithm`) |
| Scoring | `EC_utils_result_compare.R` (`EC_compare_rasters`) |
| IO / seed / cleanup | `EC_read_json.R`, `EC_utilities.R` (`EC_set_seed`), `clean_outputs.R`, `reset_json_paths.R` |

## Conventions

- **Thin tests, fat helper.** Pipeline logic lives once in the runner; each
  `test_that` is a call + assert. Keeps tests readable and DRY.
- **Config is data.** Threshold / metric / benchmark / json live in the spec, not
  scattered through code. Adding an algorithm never edits the runner.
- **Skip-safe.** The runner `skip()`s when the benchmark `.tif` is absent, so CI stays
  green until benchmarks are generated in the pinned container (below).
- **Seed discipline.** `EC_set_seed(random_seed)` + `clean_outputs()` (which re-seeds)
  before each run, so pseudo-absence draws and other stochastic steps are reproducible
  regardless of test order.
- **Metric.** Pearson where both engines share a 0–1 scale; Spearman (rank) when a
  benign monotonic rescaling would otherwise understate an exact match. Binary models
  (SRE, Circles) use footprint/TSS-style checks instead.

## Special cases

- **ANN — 50× ensemble.** A single non-convex `nnet` fit is not a reproducible object
  (arbitrary local minimum), so ANN is tested as an ensemble: the JSON sets
  `nb_run_eval = 50`, and `run_hsdm_ann_ensemble_agreement()` projects each per-split
  RUN model and averages them (→ ~0.996). A dedicated runner because the standard one
  expects a single `Proj_current` file. (See `HSDM_reproduction_report.md`.)
- **GBM — config pinned.** The `hsdm_gbm` JSON pins the book's GBM settings
  (`n.trees=10000, interaction.depth=3, shrinkage=0.01, bag.fraction=0.5, cv.folds=10`)
  so EcoCommons matches the benchmark; with matched config a single fit reproduces to
  ~0.999. Without pinning, EcoCommons falls back to biomod2's defaults and agreement
  drops to ~0.955 (a config mismatch, not a wrapper defect).
- **Circles — footprint metric.** A constant presence footprint has zero variance, so
  Pearson is undefined; `run_geographic_agreement` compares inside-cell overlap (Jaccard)
  and `may_be_na` lets it skip when the dissolved-polygon predict returns all-NA.

## Adding a new algorithm

1. Add a **spec entry** to the relevant `*_specs` list (json, modeller, pattern,
   benchmark, metric, min_cor).
2. Add a **fixture**: an EcoCommons config JSON + a committed benchmark `.tif`
   (generate it with the family's `generate_*.R` / `build_*.R` script).
3. Add a **thin `test_that`** that calls the runner with the spec.

That is exactly how SRE / FDA / ANN / GBM were added (see `build_hsdm_vulpes_fixtures.R`).

## Regenerating benchmarks (CI)

Version-sensitive learners (`gbm` / BRT absolute probabilities, and any stochastic
learner) can drift across package versions, so **benchmarks must be regenerated in
the pinned CI test image** (`ec-rpkg-ci-test-env`), never on a local dev machine —
otherwise a locally-frozen benchmark drifts against CI. Because the tests score on
correlation (and Spearman for scale-sensitive learners), benign version drift on both
sides cancels; a low Spearman means the *science* moved and must be investigated
before committing a new benchmark. See `generate_nsw14_valavi_benchmarks.R` and
`build_hsdm_vulpes_fixtures.R`.
