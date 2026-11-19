# EcoCommons SDM algorithms — engine, package versions & parameters

*EcoCommons R package `ecocommons` **1.4.2**. Schema files: `sdm-function/src/docs/*.json`. Package
versions are those installed with this EcoCommons 1.4.x build.*

## Overview — algorithm → real R package

| Algorithm | EC function | Framework | Fitting call | Underlying learner (version) |
|---|---|---|---|---|
| **BRT** | `EC_modelling_brt` | `dismo` 1.3.16 (direct) | `dismo::gbm.step()` | `gbm` 2.2.3 |
| **GBM** | `EC_modelling_gbm` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="GBM")` | `gbm` 2.2.3 |
| **GLM** | `EC_modelling_glm` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="GLM")` | `stats::glm` (base R) |
| **GAM** | `EC_modelling_gam` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="GAM")` | `mgcv` 1.9.4 |
| **RF** | `EC_modelling_rf` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="RF")` | `randomForest` 4.7.1.2 |
| **MARS** | `EC_modelling_mars` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="MARS")` | `earth` 5.3.5 |
| **CTA** | `EC_modelling_cta` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="CTA")` | `rpart` 4.1.24 |
| **FDA** | `EC_modelling_fda` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="FDA")` | `mda` 0.5.5 |
| **ANN** | `EC_modelling_ann` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="ANN")` | `nnet` 7.3.20 |
| **MaxEnt** | `EC_modelling_maxent` | `dismo` 1.3.16 (direct) | `dismo::maxent()` | maxent.jar (Java, bundled) |
| **Bioclim** | `EC_modelling_bioclim` | `dismo` 1.3.16 (direct) | `dismo::bioclim()` | `dismo` (climate envelope) |
| **SRE** | `EC_modelling_sre` | `biomod2` 4.2.2 | `BIOMOD_Modeling(models="SRE")` | `biomod2` (surface range envelope) |

**Shared biomod2 parameters** (present in every biomod2 algorithm's schema — GBM/GLM/GAM/RF/MARS/CTA/FDA/ANN/SRE):
`random_seed, nb_run_eval, data_split, prevalence, var_import, rescale_all_models, do_full_models`.
Per-algorithm sections below list only the **algorithm-specific** parameters on top of these.

---

## BRT — Boosted Regression Trees
- **Engine:** `dismo::gbm.step()` (`dismo` 1.3.16) → `gbm` 2.2.3. *Direct dismo call — not biomod2; does CV auto-tree-selection (Elith et al. 2008).*
- **Schema params (`brt.json`):** `tree_complexity, learning_rate, bag_fraction, n_folds, prev_stratify, family, n_trees, max_trees, tolerance_method, tolerance_value, random_seed`
- **Note:** `site.weights` is **internal, not exposed** — currently **unit weights** (dismo's default). Background down-weighting is *proposed but not yet applied* (see `BRT_site_weights_downweight_proposal.md`). Full argument mapping in `dismo_gbm_step_BRT_reference`.

## GBM — Generalized Boosting Model
- **Engine:** `biomod2` GBM → `gbm::gbm()` 2.2.3. *Fixed `n.trees`, no auto-selection (unlike BRT).*
- **Schema params → `gbm::gbm` args:** `distribution, n_trees, interaction_depth, n_minobsinnode, shrinkage, bag_fraction, train_fraction, cv_folds` (+ shared biomod2 params)

## GLM — Generalized Linear Model
- **Engine:** `biomod2` GLM → `stats::glm()` (base R).
- **Schema params:** `type` (simple/quadratic/polynomial), `interaction_level`, `test` (AIC/BIC/none), `family`, `mustart`, `control_epsilon`, `control_maxit`, `control_trace` (+ shared biomod2 params)

## GAM — Generalized Additive Model
- **Engine:** `biomod2` GAM → `mgcv::gam()` 1.9.4.
- **Schema params → `mgcv::gam` args:** `k` (basis dimension), `method`, `optimizer`, `select`, `interaction_level`, `family`, `control_irls.reg`, `control_epsilon`, `control_maxit`, `control_mgcv.tol`, `control_mgcv.half`, `control_trace` (+ shared biomod2 params)

## RF — Random Forest
- **Engine:** `biomod2` RF → `randomForest::randomForest()` 4.7.1.2.
- **Schema params → `randomForest` args:** `do.classif` (classification vs regression), `ntree`, `mtry`, `nodesize`, `maxnodes` (+ shared biomod2 params)

## MARS — Multivariate Adaptive Regression Splines
- **Engine:** `biomod2` MARS → `earth::earth()` 5.3.5 (with `glm=binomial`, prevalence weights).
- **Schema params → `earth` args:** `type`, `interaction_level` (→ degree), `nk`, `penalty`, `thresh`, `nprune`, `pmethod` (+ shared biomod2 params)

## CTA — Classification Tree Analysis
- **Engine:** `biomod2` CTA → `rpart::rpart()` 4.1.24.
- **Schema params → `rpart.control` args:** `method`, `control_minbucket`, `control_minsplit`, `control_cp`, `control_maxcompete`, `control_maxsurrogate`, `control_usesurrogate`, `control_xval`, `control_surrogatestyle`, `control_maxdepth` (+ shared biomod2 params)

## FDA — Flexible Discriminant Analysis
- **Engine:** `biomod2` FDA → `mda::fda()` 0.5.5.
- **Schema params:** `method` (+ shared biomod2 params)

## ANN — Artificial Neural Network
- **Engine:** `biomod2` ANN → `nnet::nnet()` 7.3.20.
- **Schema params → `nnet` args:** `nbcv` (CV to pick size/decay), `size` (hidden units), `decay`, `rang`, `maxit` (+ shared biomod2 params)

## MaxEnt — Maximum Entropy
- **Engine:** `dismo::maxent()` (`dismo` 1.3.16) → **maxent.jar** (Java, bundled in dismo). *Direct dismo call.*
- **Schema params (`maxent.json`):** `maximumiterations, defaultprevalence, linear, quadratic, product, threshold, hinge, lq2lqptthreshold, l2lqthreshold, hingethreshold, betamultiplier, beta_threshold, beta_categorical, beta_lqp, beta_hinge, random_seed`

## Bioclim — Climate Envelope
- **Engine:** `dismo::bioclim()` (`dismo` 1.3.16). *Direct dismo call; percentile climate envelope (Nix 1986; Booth et al. 2014).*
- **Schema params (`bioclim.json`):** `random_seed` only — Bioclim has no tunable hyper-parameters.

## SRE — Surface Range Envelope
- **Engine:** `biomod2` SRE (rectilinear range envelope; no external learner package).
- **Schema params:** `quant` (quantile for the envelope) (+ shared biomod2 params)

---

*Not covered here (non-SDM / geographic-only / trait models): `geodist, geoidw, convhull, circles,
voronoihull, range_bagging, climatch`, and the `speciestrait_*` / `traitdiff_*` functions.*
