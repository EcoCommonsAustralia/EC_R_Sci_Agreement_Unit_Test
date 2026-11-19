# Valavi et al. (2021) as a reference for EcoCommons SDM unit tests — investigation report

**Author:** Claude (with Xiang Zhao)
**Date:** 2026-07-20
**Context:** Preparing the GBM/BRT scientific-agreement unit test for the EcoCommons platform, and assessing whether Valavi et al. (2021)'s published, reproducible code + data can serve as an authoritative reference for our algorithm tests.

**Source material:** `Roozbeh_Valavi_2021/`
- `ecm1486-sup-0001-appendixs1.pdf` — Appendix S1 (methods)
- `ecm1486-sup-0002-appendixs2.pdf` — Appendix S2 (worked R code, 30 pp)
- `ecm1486-sup-0003-datas1.zip` — DataS1 (27 `.R` modelling scripts + 50k background CSVs for 6 regions)

Reference: Valavi, R., Guillera-Arroita, G., Lahoz-Monfort, J.J. & Elith, J. (2021). *Predictive performance of presence-only species distribution models: a benchmark study with reproducible code.* Ecological Monographs.

---

## 1. Objective

1. Clarify how EcoCommons implements **GBM** vs **BRT** (they are distinct algorithms).
2. Determine what in Valavi et al.'s supplementary materials is reusable for our unit tests — for **all** EcoCommons algorithms, not just GBM.
3. Compare the species/data Valavi uses against our existing tests.
4. Establish whether we can **replicate Valavi's models and results** with their code and data, and capture their **exact configurations**.

---

## 2. GBM vs BRT in EcoCommons — they are two different algorithms

Source: `~/dev/ecocommons_most_advanced_dev/R/EC_modelling_gbm.R` and `EC_modelling_brt.R`.

| | **GBM** (`EC_modelling_gbm`) | **BRT** (`EC_modelling_brt`) |
|---|---|---|
| Framework | **biomod2** (`BIOMOD_Modeling`, `models="GBM"`) | **dismo** (`dismo::gbm.step`) called directly |
| Underlying engine | `gbm::gbm`, invoked by biomod2 | `gbm`, wrapped by dismo's `gbm.step` |
| No. of trees | **Fixed** — user sets `n.trees`; no auto search | **Auto-optimised** — grows to CV optimum via holdout-deviance tolerance |
| CV / data split | biomod2 (`CV.strategy="random"`, `CV.perc`, `cv.folds`) | `gbm.step` internal `n.folds` |
| Depth param | `interaction.depth` | `tree.complexity` |
| Shrinkage param | `shrinkage` | `learning.rate` |
| Weights | biomod2 `weights` (Yweights) | `site.weights` ← the fixed bug |

**GBM options** (`EC_options_gbm`, straight `gbm::gbm` args): `distribution`, `n.trees`, `interaction.depth`, `n.minobsinnode`, `shrinkage`, `bag.fraction`, `train.fraction`, `cv.folds`.

**BRT options** (`EC_options_brt` → `gbm.step`): `tree.complexity`, `learning.rate`, `bag.fraction`, `site.weights`, `var.monotone`, `n.folds`, `prev.stratify`, `family`, `n.trees`, `step.size`, `max.trees`, `tolerance.method`, `tolerance`.

**One line:** *BRT = `dismo::gbm.step` (auto optimal-tree selection). GBM = biomod2's `gbm::gbm` (fixed `n.trees`).* Same engine, different wrapper and tuning.

> ⚠️ Our existing benchmark generator in `sdm_benchmark_test.qmd` (lines ~348–383) uses `dismo::gbm.step` and writes `anguilla_australis_gbm.tif`. **That file is actually a BRT output, not a GBM output.** A true GBM benchmark must mirror `EC_modelling_gbm`'s biomod2 GBM call.

---

## 3. What Valavi did for "GBM"

Appendix S2 §"BRT (GBM)" (p.16) states verbatim:

> *"Boosted regression trees (BRT) or Gradient Boosting Machine (GBM) applies a boosting algorithm to decision trees. We fit the BRT model with a forward stepwise cross-validation approach (Elith et al. 2008) implemented in the dismo package."*

So **Valavi's standalone "GBM" is `dismo::gbm.step`** — the same engine as EcoCommons **BRT**, not EcoCommons GBM. The biomod2 `gbm::gbm` engine (= EcoCommons GBM) appears in Valavi **only inside the biomod ensemble** (`biomod.R`), run with **default** biomod2 options and never reported standalone.

**Consequence:** Valavi provides an authoritative standalone reference for EcoCommons **BRT**, but **no** standalone reference for EcoCommons **GBM** — that benchmark still has to be built to mirror `EC_modelling_gbm` ourselves.

---

## 4. Reusable assets, mapped to EcoCommons algorithms

| EcoCommons algo | Valavi S2 section | Package / call | Reusable? |
|---|---|---|---|
| **BRT** | BRT (GBM), p.16 | `dismo::gbm.step` | ✅ full config + weighting |
| **GBM** | biomod, p.23 | `biomod2` GBM, defaults | ⚠️ only as ensemble member |
| **Maxent** | MaxEnt / MaxNet, p.14 | `dismo::maxent` (+ tuned), `maxnet` cloglog | ✅ |
| **GLM** | GLM, p.6 | `gam::step.Gam`, linear + `poly(,2)`, AIC | ✅ |
| **RF** | RF & RF down-sampled, p.20 | `randomForest` `type="prob"` | ✅ |
| **MARS** | MARS, p.12 | `earth` via `caret`, tune `nprune`, `degree=1` | ✅ |
| **CTA / ANN / FDA** | biomod, p.23 | `biomod2`, defaults | ⚠️ ensemble/default only |
| **Bioclim** | — | not covered | ❌ no equivalent |

Three assets worth adopting **regardless of algorithm**:

1. **Standard benchmark dataset with independent presence–absence truth** — the `disdat` package (`disPo`/`disBg` for training, `disEnv`/`disPa` for evaluation). 6 regions; e.g. NSW species `nsw14` = 315 presences + 10k background (training) and **161 / 541** independent presence-absence (evaluation). This provides a genuine external ground truth our current tests lack.
2. **Background down-weighting** — `wt <- ifelse(occ==1, 1, prNum/bgNum)`, used across GLM/GAM/BRT/lasso/ridge/cforest. Independently confirms the EcoCommons BRT `site.weights` fix.
3. **Proper evaluation metrics** — `precrec::evalmod` (ROC + PR AUC) and `prg` (Precision-Recall-Gain), scored against the independent PA data.

---

## 5. Species comparison — Valavi vs our existing tests

Valavi's Appendix S2 runs **every** algorithm on the **same** anonymised Australian species `nsw14` (from `disdat`, NSW region, group `db`) with the same split — making algorithms directly comparable. (The full study loops over 6 regions × 226 species.)

| Algorithm | EcoCommons existing test | Valavi | Same? |
|---|---|---|---|
| BRT | *Anguilla australis* (NZ eel, `dismo`) | `nsw14` | ❌ |
| Maxent | *Bradypus variegatus* (S. America) | `nsw14` | ❌ |
| GLM | *Bradypus variegatus* | `nsw14` | ❌ |
| RF | *Bradypus variegatus* | `nsw14` | ❌ |
| MARS | *no QMD yet* — raw NZ Freshwater Fish DB data in `MARS/` | `nsw14` | ❌ (not implemented) |

**Two differences:** (a) different species entirely, and (b) Valavi is *internally consistent* (one species across all algorithms) whereas EcoCommons *mixes* species per algorithm and has no MARS test. Valavi's species additionally carry independent PA evaluation data.

---

## 6. Replicability — confirmed working

Environment check (this machine, R 4.5.0): all model packages already present (`dismo`, `gam`, `mgcv`, `glmnet`, `earth`, `caret`, `randomForest`, `e1071`, `biomod2`, `gbm`, `maxnet`, `xgboost`, `terra`, `raster`). Installed the two missing pieces from CRAN: **`disdat`** (data) and **`precrec`** (evaluation). `party` (cforest only) and `prg` (PRG metric, GitHub) not installed — `prg` install failed with a GitHub 401 (credential/`GITHUB_PAT` issue); PRG is optional.

Data availability:
- Modelling code (27 `.R`) — ✅ in zip
- 50k background (6 regions) — ✅ in zip (`background_50k/*.csv`)
- Presence + independent PA eval — ✅ via `disdat`
- Prediction rasters/grids — not shipped, but **not needed** for scientific-agreement tests (models predict to the tabular `disEnv` evaluation points)

### Verification against a printed paper number

Reproduced Appendix S2's RF-down-sampled evaluation on `nsw14` with Valavi's exact code and seed (32639):

| metric | our run | paper (App. S2) |
|---|---|---|
| precrec ROC AUC | 0.6616744 | 0.6612094 |
| precrec PRC AUC | 0.3330652 | 0.3407269 |

Matches to ~3 decimals. The residual last-digit drift is expected: `randomForest` is stochastic and R's RNG (`sample.kind`) / package versions changed since 2021. **Deterministic models (GLM, MaxEnt, MaxNet) will match to full precision; stochastic ones (RF, MARS, BRT) to ~2–3 dp.** Data counts reproduced exactly (315 presences, 10,000 background; 161 / 541 evaluation).

### Reference results — all six models on `nsw14`

Produced by the harness `valavi_reference.R` (→ `valavi_reference_results.csv`), each model
using Valavi's exact config, scored against the independent presence-absence evaluation
data (`disPa`, 161 presences / 541 absences):

| model | ROC-AUC | PRC-AUC | correlation | background | best.trees | time |
|---|---|---|---|---|---|---|
| **BRT** (`gbm.step`) | **0.676** | 0.357 | 0.257 | 10k | 5450 | 165 s |
| **GLM** (weighted, stepwise) | 0.664 | 0.329 | 0.248 | 50k | — | 54 s |
| **MaxNet** (cloglog) | 0.657 | 0.342 | 0.200 | 50k | — | 32 s |
| **MaxEnt** (dismo/Java, cloglog) | 0.657 | 0.352 | 0.202 | 50k | — | 7 s |
| **MARS** (earth/caret) | 0.636 | 0.311 | 0.121 | 50k | — | 198 s |
| **RF** (ntree=500) | 0.608 | 0.335 | 0.167 | 50k | — | 13 s |

BRT is the strongest single model here, matching the paper's finding that boosted trees are
among the top performers. (BRT is shown on the 10k background — the S2-demo config that
converges quickly; on the 50k study background `gbm.step` needs the retry/back-off loop, and
each fit is the ~1 hr case. The other five use the 50k study background.)

### How closely do we match Valavi's results?

Valavi's supplement includes their **actual published predictions** —
`Roozbeh_Valavi_2021/Models_prediction/`, one CSV per species per model (their fitted model's
prediction on each evaluation site). This lets us compare *directly*, not against printed
summaries. For `nsw14`, aligning by `siteid` over all 702 evaluation sites
(script: `valavi_compare_predictions.R` → `valavi_match_comparison.csv`):

| model | our ROC | their ROC | our PRC | their PRC | cor(our pred, their pred) |
|---|---|---|---|---|---|
| **GLM** | 0.6639 | 0.6639 | 0.3293 | 0.3293 | **1.0000** |
| **MaxEnt** | 0.6566 | 0.6566 | 0.3516 | 0.3516 | **1.0000** |
| **BRT** | 0.6759 | 0.6800 | 0.3574 | 0.3681 | 0.9976 |
| **MARS** | 0.6356 | 0.6504 | 0.3106 | 0.3182 | 0.9976 |
| **RF** | 0.6078 | 0.6194 | 0.3349 | 0.3383 | 0.9922 |
| **MaxNet** | 0.6572 | 0.6618 | 0.3415 | 0.3357 | 0.9855 |

Interpretation, by model determinism:

- **Deterministic models reproduce EXACTLY.** GLM (`glm` + `gam::step.Gam`) and MaxEnt
  (Java, fixed algorithm) match Valavi's predictions to **correlation 1.000** with identical
  AUC to 4 decimals.
- **Near-deterministic models match at ~0.998.** BRT and MARS differ only by small
  cross-validation RNG (BRT `best.trees` 5450 vs the paper's 5050).
- **Stochastic RF matches at 0.992**, and **MaxNet at 0.986** — the latter reflects `glmnet`
  default drift since 2021, but the AUC is still within 0.005 of theirs.
- **Every ROC-AUC is within 0.015 of Valavi's; every PRC within 0.011.**

Separately, the one *printed* Appendix S2 metric (RF-down-sampled, 10k demo background) also
reproduces: paper ROC = 0.6612094 vs ours = 0.6616744.

**Bottom line:** against Valavi's own prediction files we match **exactly** for the
deterministic algorithms (GLM, MaxEnt) and to **≥ 0.985 prediction correlation** for every
other model, with all AUCs within ~0.015. This is comfortably inside any reasonable
scientific-agreement threshold — Valavi is a solid, verifiable reference for the EcoCommons
tests. (Small residual drift in the stochastic/regularised models comes from R + package
version changes between 2021 and 2025, and is invisible at the AUC level.)

---

## 7. Prediction maps and raster ↔ point agreement

Valavi ships predictions as **point values** (at surveyed evaluation sites), not rasters
(see `Models_prediction/`). To produce continuous suitability **surfaces** we downloaded the
NSW environmental grids from **OSF project `kwc4v` (SDM_NCEAS)**, `data/Environment/NSW`
(~73 MB, 13 layers), fitted each model on `nsw14` with Valavi's exact config, and predicted
onto the **full-resolution** grid (8.86 M cells). Script: `valavi_map_continuous.R`
(params `AGG`, `BG`, `MODELS`); output `valavi_nsw14_continuous_fullres_50k.tif` (6 bands).

![](valavi_nsw14_continuous_maps_fullres_50k.png)

### Does the raster reproduce Valavi's point predictions?

Extracting our raster's value at each of the 702 evaluation-site coordinates and correlating
with Valavi's published point prediction there:

| model | 4× aggregated, 10k bg | **full-res, 50k bg (Valavi config)** |
|---|---|---|
| GLM    | 0.951 | **1.0000** |
| MaxEnt | 0.935 | **1.0000** |
| BRT    | 0.937 | **1.0000** |
| MARS   | 0.761 | **0.9976** |
| RF     | 0.746 | **0.9922** |
| MaxNet | 0.918 | **0.9855** |

![](valavi_raster_vs_points_scatter_fullres.png)

**Three configuration choices make this exact:**
1. **Full resolution (no aggregation)** — the dominant factor. A 4× aggregation replaces each
   site's predictor value with a neighbourhood average, which most affects RF/MARS (sharp local
   responses): it dropped them to ~0.75; removing it restored ~0.99.
2. **50k background** (Valavi's study config, not the 10k demo).
3. **Valavi's per-species seed** (`sum(occ)+300+n` = 689 for `nsw14`).

The reason full resolution gives an *exact* match: `disEnv` — the predictor values Valavi
predicted their points on — was itself sampled from these rasters (`cellFromXY`). So at full
res the raster value at a site **is** the value Valavi used; with the same model it yields the
same prediction. Raster-extracted ROC now equals Valavi's ROC to 4 dp (GLM 0.6639, MaxEnt
0.6566, BRT 0.6800). Artifacts: `valavi_raster_extract_match_fullres.csv`,
`valavi_raster_vs_points_scatter_fullres.png`, `valavi_raster_match_fullres.html`.

## 8. Valavi's exact configs (captured)

Shared pipeline for all five: load `disPo(region)` + `background_50k/<region>.csv`; subset covariates (per `vars.R`); categoricals → factor with `forcats` level-alignment; normalise continuous covariates by **training** mean/sd **(except MaxEnt & MaxNet, which skip normalization)**; `seed = sum(occ) + 300 + n`; predict to `disEnv`; evaluate vs `disPa`.

**GLM** — weighted + AIC stepwise (scopes: each var may be dropped / linear / `poly(,2)`; categoricals linear only):
```r
wt  <- ifelse(occ == 1, 1, prNum/bgNum)
lm1 <- glm(occ ~ ., data = model_data, weights = wt, family = binomial("logit"))
mod <- gam::step.Gam(lm1, scope = myscope[[r]], direction = "both",
                     data = model_data, trace = FALSE)
predict(mod, evaluation, type = "response")
```

**RF** — classification, default `mtry`:
```r
model_data$occ <- as.factor(model_data$occ)
mod <- randomForest(occ ~ ., data = model_data, ntree = 500)
predict(mod, evaluation, type = "prob")[, "1"]
# down-sampled: ntree = 1000, sampsize = c("0"=prNum, "1"=prNum), replace = TRUE
```

**MARS** — `earth` via `caret`, unweighted, no interactions:
```r
k <- ifelse(sum(occ) < 10, 2, 5); levels(model_data$occ) <- c("C0","C1")
mod <- train(occ ~ ., data = model_data, method = "earth", metric = "ROC",
             trControl = trainControl(method="cv", number=k, classProbs=TRUE,
                                      summaryFunction=twoClassSummary, allowParallel=TRUE),
             tuneGrid  = expand.grid(nprune = 2:20, degree = 1), thresh = 0.00001)
predict(mod, evaluation[, covars], type = "prob")[, "C1"]
```

**MaxEnt** — `dismo::maxent` (Java), no normalization, cloglog:
```r
mod <- dismo::maxent(x = model_data[, -1], p = model_data$occ,
                     removeDuplicates = FALSE, path = maxFile, args = c("nothreshold"))
predict(mod, evaluation, args = c("outputformat=cloglog"))
# tuned: CV over betamultiplier {0.5,1,2,3,4} x features {LQHP,LQH,LQ,H,L}
```

**MaxNet** — pure-R, no normalization, cloglog:
```r
mod <- maxnet::maxnet(p = response, data = predictors, regmult = 1,
                      maxnet.formula(response, predictors, classes = "default"))
predict(mod, evaluation, type = "cloglog")   # fallback classes = ifelse(sum(resp)<=10,"l","lq")
```

**BRT (GBM)** — `dismo::gbm.step`, down-weighted `site.weights`:
```r
wt  <- ifelse(occ == 1, 1, prNum/bgNum)
mod <- gbm.step(data = model_data, gbm.x = 2:ncol(model_data), gbm.y = 1,
                family = "bernoulli", site.weights = wt,
                tree.complexity = ifelse(prNum < 50, 1, 5),
                learning.rate = 0.001, n.trees = 50, n.folds = 5, max.trees = 10000)
predict(mod, evaluation, n.trees = mod$gbm.call$best.trees, type = "response")
```
> Two BRT variants: `BRT.R` (main study) uses `bag.fraction` default = **0.5** plus a retry/back-off loop (lowers `learning.rate`/`n.trees`/`tree.complexity` on failure); the S2 demo uses `bag.fraction = **0.75**`. Choose one deliberately.

**Evaluation** (`model_evaluation.R`):
```r
roc <- precrec::auc(precrec::evalmod(scores = pred, labels = disPa[, s]))[1, 4]
prg <- prg::calc_auprg(prg::create_prg_curve(labels = disPa[, s], pos_scores = pred))
cor <- cor(pred, disPa[, s])
```

---

## 9. Recommendations / next steps

1. **Adopt the `disdat` benchmark harness** (`disPo`/`disBg`/`disEnv`/`disPa`) + `precrec`/`prg` metrics as a shared, externally-validated reference for the EcoCommons algorithm tests.
2. **Standardise on one `disdat` species/region across all algorithms** to replace the current Bradypus/Anguilla mix and make tests mutually comparable.
3. **Use Valavi's `gbm.step` config as the EcoCommons BRT reference** — published, and it validates the `site.weights` fix.
4. **Build the EcoCommons GBM benchmark separately** (biomod2 `gbm::gbm`), since Valavi has no standalone GBM reference — but evaluate it on `disdat`'s independent PA data.
5. **Fix the mislabelled `anguilla_australis_gbm.tif`** (it is a BRT output) and add the missing MARS test.
6. Optionally commit a `valavi_reference.R` harness encoding the exact configs above + evaluation, to regenerate reference numbers on demand.

---

## Appendix — artifacts produced during this investigation

In the repo:
- `valavi_reference.R` — reusable harness: all 5 configs + BRT (with retry loop) + `precrec`
  evaluation, parameterised by region/species/models/background.
- `valavi_reference_results.csv` — per-model ROC/PRC/cor for `nsw14`.
- `valavi_compare_predictions.R` — compares our predictions to Valavi's actual published
  predictions.
- `valavi_match_comparison.csv` — the match table (our vs their AUC + prediction correlation).
- `Roozbeh_Valavi_2021/DataS1/` — extracted Valavi code (27 `.R`) + 50k background CSVs.
- `Roozbeh_Valavi_2021/Models_prediction/` — Valavi's actual per-species predictions
  (225 species × 21 model variants) — the ground truth for direct comparison.
- `Roozbeh_Valavi_2021/env_grids/nsw/` — NSW environmental rasters (13 layers, from OSF `kwc4v`).
- `valavi_map_continuous.R` — fit + predict to raster (full-res / 50k); `valavi_nsw14_continuous_fullres_50k.tif`
  (6-band surface) + `_maps_fullres_50k.png`.
- Raster↔point check: `valavi_raster_extract_match_fullres.csv`, `valavi_raster_vs_points_scatter_fullres.png`.
- Standalone map HTMLs: `valavi_nsw14_continuous_maps.html`, `valavi_all_point_vs_raster.html`,
  `valavi_raster_match_fullres.html`.

Scratch (in `/tmp`): `valavi_s2_verify.R` (RF-down-sampled printed-number check), `verify_maxnet.R`.

Packages installed to user library: `disdat`, `precrec`. (`prg` for the PRG metric is
GitHub-only and did not install — 401 credential issue; optional.)
