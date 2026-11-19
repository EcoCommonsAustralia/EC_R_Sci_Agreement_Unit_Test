# HSDM reproduction — SRE / FDA / ANN / GBM / GLM / GAM / MARS / CTA agreement tests

Eight `biomod2` learners — **SRE, FDA, ANN, GBM** (the first four, added earlier) and
**GLM, GAM, MARS, CTA** (the deterministic batch) — are validated against **our verbatim
reproduction of Guisan, Thuiller & Zimmermann's *Habitat Suitability and Distribution
Models* (2017)** on the book's *Vulpes vulpes* data. The benchmark is *the projection we
made*, not a frozen EcoCommons snapshot, so the test asks: **does EcoCommons reproduce
the book?**

- **Fixtures / benchmarks:** `ecocommons_debug/tests/testthat/input_files/sdm_projection_agreement/hsdm_vulpes_input/`, built by `build_hsdm_vulpes_fixtures.R`.
- **Data:** the book's `mammals_and_bioclim_table` — 4,203 presences / 4,339 absences on a 1.5° global grid, predictors `bio3 / bio7 / bio11 / bio12`.
- **Reproduction + cross-version harness:** the `hsdm` companion repo (`HSDM_report_SRE_FDA_ANN_GBM.html`, `docker_sre/`).
- **Reader-facing write-up:** `notebook-blog/notebooks/sdm_agreement/EC_sdm_agreement.qmd`.

## Results

| Algorithm | Book § | Engine | Nature | Pearson | Spearman | Test config |
|---|---|---|---|---|---|---|
| **SRE** | 9.2 | `biomod2::bm_SRE` | deterministic | **1.000** | **1.000** | quant 0.025, single |
| **GLM** | 10.2 | `stats::glm` | deterministic | **1.000** | **1.000** | linear, logit, no stepwise |
| **GAM** | 10.3 | `mgcv::gam` | deterministic | **1.000** | **1.000** | default `s()`, k=−1 |
| **MARS** | 10.4 | `earth` | deterministic | **1.000** | **1.000** | degree 1 (`Mars_int1`) |
| **CTA** | 11.2 | `rpart` | deterministic | **1.000** | **1.000** | `method="class"`, xval=10 |
| **FDA** | 11.3 | `mda::fda` (MARS) | deterministic | **0.999** | **1.000** | method=mars, single |
| **ANN** | 11.4 | `nnet` | stochastic (random init) | **0.996** | **0.993** | **50× ensemble** |
| **GBM** | 12.3 | `gbm` | stochastic (bagging) | **0.999** | **0.999** | book config, single |

All eight pass. Threshold is 0.99 for every deterministic learner and GBM, 0.95 for the
ANN ensemble. The four deterministic additions (GLM/GAM/MARS/CTA) reproduce **exactly**
(1.000) — same "easy" class as SRE.

## Key findings

### 1. Reproducibility tracks determinism

The **shape** of the benchmark-vs-EcoCommons scatter diagnoses *how* they agree, and
the cause tells you whether it can be fixed:

- **Straight line** — deterministic, exact (SRE).
- **Clean S-curve** — deterministic *monotonic rescaling*: identical ranking (Spearman
  = 1.000), slightly different value scale. Benign; Spearman sees through it. (FDA.)
- **Almond cloud** — *stochastic* noise, widest at p ≈ 0.5, pinched at 0/1, tracking
  `p(1−p)`. Can be averaged away. (GBM thin, single-fit ANN fat.)

### 2. ANN — a single fit is not a reproducible object → 50× ensemble

A single `nnet` is non-convex: it lands in an **arbitrary local minimum** set by its
random starting weights. Across seeds on this data the fitted model's quality swings
from **AUC 0.73 to 0.97**. Two independent implementations (ours vs EcoCommons) never
start from the same weights, so a single-fit ANN reproduces only to **~0.81** — and
neither is even reproducible run-to-run.

We could not reach EcoCommons' ANN seed: biomod2 hard-codes `seedval = 555` inside
`bm_CVnnet` (`R/bm_CVnnet.R`) and exposes no seed/`Wts` knob, so it always returns the
*same one arbitrary fit* — reproducible but not *correct* (555's valley is average, not
optimal). So the fix is to change what we test: an **ensemble**. Averaging 50 `nnet`
fits (each on a random 80/20 split, `nb_run_eval = 50`) converges to the stable
*expected* prediction — a well-defined, reproducible target:

- single fit: EcoCommons ↔ ours = 0.81, **not** reproducible run-to-run
- **50× ensemble: 0.996**, and the EcoCommons ensemble is reproducible run-to-run at **0.999**

Convergence with N (two independent N-ensembles agreeing): N=10 → 0.99, N=50 → 0.999.
*You cannot reproduce one coin flip; you can reproduce the average of 50.* This is a
deliberate, strictly-better change from the book's single fit (documented in code as
"CHANGED FROM THE BOOK").

### 3. GBM — the 0.955 was a config mismatch, NOT bagging noise

GBM first read 0.955. We hypothesised per-tree bagging (`bag.fraction = 0.5`) noise and
tested a 10× ensemble — but a matched-config **single fit already gave 0.9998**, and the
ensemble added nothing. The real cause: the benchmark used the **book's GBM config**
(10,000 trees, depth 3, shrinkage 0.01) while the EcoCommons `hsdm_gbm` JSON set no GBM
params → biomod2's **defaults** (≈2,500 trees, depth 7, shrinkage 0.001). Two different
models.

**Fix:** pin the book config in the JSON (`n.trees=10000, interaction.depth=3,
shrinkage=0.01, bag.fraction=0.5, cv.folds=10`) → single fit reproduces to **0.999**, no
ensemble needed. GBM's bagging noise is already averaged away by its 10,000-tree
ensemble; that's why its almond was thin. Lesson: match the config before blaming the
learner.

### 4. FDA — the S is a deterministic hairline, not a defect

FDA's Pearson 0.9985 with Spearman 1.000 is a rank-preserving monotonic hairline: biomod2's
wrapped `mda::fda` fit vs a bare `mda::fda` fit differ by a MARS-knot whisker. Verified it
is **not** rescaling (both `rescale_all_models = false`), **not** the prediction transform
(biomod2 uses the identical `predict(fda, type="posterior")[,2]`), and **not** the case
weights (weighted benchmark = 0.99848 ≈ unweighted 0.99850; and EcoCommons *unweighted* =
0.99850 too, on this balanced data). Spearman = 1.000 already certifies exact rank
agreement — nothing to fix.

### 5. Cross-R-version determinism study (R 3.4.1 vs R 4.5.0)

Re-running the book's own code under a pinned Docker image (`rocker/r-ver:3.4.1`; biomod2
3.3-7 / mda 0.4-9 / nnet 7.3-12 / gbm 2.1.3 / mgcv 1.8-17 / earth 4.5.1 / rpart 4.1-11 /
`stats` base) vs current CRAN, diffed cell-by-cell across all eight learners:

| Learner | Nature | Versions (2017 → 2025) | Cross-version agreement |
|---|---|---|---|
| SRE | deterministic | biomod2 3.3-7 → 4.2-2 | **100% cells identical** (also identical to modern `bm_SRE`) |
| GLM | deterministic (IRLS) | `stats` base | **r = 1.000** (max Δ 6×10⁻¹⁵, bit-identical) |
| CTA | deterministic tree | rpart 4.1-11 → 4.1-24 | **8542/8542 cells identical** |
| MARS | deterministic (earth) | earth 4.5.1 → 5.3.5 | **r = 1.000** (max Δ 1×10⁻¹³, bit-identical) |
| FDA | deterministic (MARS) | mda 0.4-9 → 0.5-5 | **r = 1.000** (bit-identical) |
| GAM | deterministic (penalised) | mgcv 1.8-17 → 1.9-4 | r = 0.99995 (max Δ 0.05) — mgcv smoothing drift |
| GBM | stochastic (bagging + CV) | gbm 2.1.3 → 2.2.3 | r = 0.9997 |
| ANN (single) | stochastic (random init) | nnet 7.3-12 → 7.3-20 | r = 0.945 |
| ANN (15× ensemble) | stochastic, averaged | nnet 7.3-12 → 7.3-20 | **r = 0.997** |

Two clean lessons. (1) The 2×2 (R build × nnet version) isolated the **ANN** divergence to
the **compiled floating-point environment** (R build + compiler + CPU + `libm`), **not** the
`nnet` package version (same source, same container → bit-identical). (2) Among the
deterministic learners, only **GAM** drifted (r = 0.99995), and its cause is categorically
different from ANN's: `mgcv`'s smoothing implementation *changed* between versions (a
deliberate algorithm update), whereas GLM/CTA/MARS/FDA/SRE are bit-identical because their
algorithms are fixed. Harness in `hsdm_repro/docker_sre/` (`run_glm.R`, `run_gam.R`,
`run_mars.R`, `run_cta.R`; earth 4.5.1 installed from CRAN Archive via `install_earth.R`).

### 6. The deterministic batch (GLM / GAM / CTA) reproduces exactly — MARS took the right book variant

GLM, GAM and CTA have **no RNG in the fit**, so the book's bare call is an exact
reproducible target: each reproduced to **Pearson 1.000** once the JSON pinned biomod2 to
the matching config (GLM linear/logit/no-stepwise; GAM default `s()` with k=−1; CTA rpart
defaults + xval=10). Correlation is scale-invariant, so biomod2's 0–1000 rescaling vs the
book's 0–1 probabilities is irrelevant.

**MARS was the one snag, and it's a parameterisation lesson.** A first pass benchmarking
against the book's degree-2 `Mars_int2` gave only **Spearman 0.965 / Pearson 0.984** — and
Pearson > Spearman means genuine rank changes, i.e. a *different model*, not a rescale.
Cause: biomod2 4.2.2 encodes MARS interactions through `bm_MakeFormula(interaction.level)`,
**not** through `earth`'s own `degree=` argument (it never passes `degree`). So the book's
degree-2 earth is structurally unreachable via biomod2. But the book *also* fits
**`Mars_int1` (degree 1, additive, `glm=list(family=binomial)`)** — which is exactly
biomod2's exposed form. Benchmarking against `Mars_int1` with `interaction_level=0` →
**1.000**. Lesson (again): match the config to what the wrapper can actually fit before
blaming the learner.

## Provenance

- `build_hsdm_vulpes_fixtures.R` builds the input fixtures (occurrence/absence CSVs, bio
  `.tif`, region JSON) and the **eight** benchmark `.tif` from the book's verbatim configs.
- The ANN benchmark is a **50× 80/20 ensemble** (not a single fit); GBM is the **book
  config** single fit. Both must be regenerated in the pinned CI container (version-
  sensitive learners) — the tests score on correlation so benign version drift cancels.
  The four deterministic benchmarks (GLM/GAM/MARS/CTA) are single fits.
- Config is pinned in the eight `hsdm_*_sci_agreement.json` files (`nb_run_eval`,
  `size`/`decay` for ANN; the full GBM config; the linear/`s()`/degree-1/rpart options for
  the deterministic four), so EcoCommons matches the benchmark.
