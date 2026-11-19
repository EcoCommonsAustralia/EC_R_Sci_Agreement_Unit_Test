# BRT — `dismo::gbm.step()` argument reference

*Engine: `dismo` 1.3-16 → `gbm` (2.2.3 installed / 2.3.1 latest). Used by EcoCommons `EC_modelling_brt()`.*

**Signature**

```r
gbm.step(data, gbm.x, gbm.y,
         offset = NULL, fold.vector = NULL,
         tree.complexity = 1, learning.rate = 0.01, bag.fraction = 0.75,
         site.weights = rep(1, nrow(data)), var.monotone = rep(0, length(gbm.x)),
         n.folds = 10, prev.stratify = TRUE, family = "bernoulli",
         n.trees = 50, step.size = n.trees, max.trees = 10000,
         tolerance.method = "auto", tolerance = 0.001,
         plot.main = TRUE, plot.folds = FALSE, verbose = TRUE, silent = FALSE,
         keep.fold.models = FALSE, keep.fold.vector = FALSE, keep.fold.fit = FALSE, ...)
```

## Required — data & response

| argument | default | value / options |
|---|---|---|
| `data` | — | training data frame |
| `gbm.x` | — | predictor columns (names or indices) |
| `gbm.y` | — | response column (name or index) |

## Case weights & per-site inputs

| argument | default | other options / allowed values |
|---|---|---|
| `site.weights` | `rep(1, n)` (unit) | any non-negative vector of length `nrow(data)`; **down-weighted** `ifelse(pa==1, 1, prNum/bgNum)` = EcoCommons default; or custom |
| `var.monotone` | `rep(0, p)` | per-predictor: **−1** decreasing, **0** none, **+1** increasing |
| `offset` | `NULL` | numeric offset vector |
| `fold.vector` | `NULL` | integer vector assigning rows to CV folds |

## Boosting hyper-parameters

| argument | default | other options / range |
|---|---|---|
| `tree.complexity` | `1` | positive integer; 1 = additive, 2–5 for interactions |
| `learning.rate` | `0.01` | `0 < lr ≤ 1`; typically 0.001–0.1 |
| `bag.fraction` | `0.75` | `0 < f ≤ 1`; commonly 0.5–0.75 |
| `family` | `"bernoulli"` | `"poisson"`, `"laplace"`, `"gaussian"` |
| `n.trees` | `50` | positive integer (initial trees) |
| `step.size` | `n.trees` (50) | positive integer (trees added per CV step) |
| `max.trees` | `10000` | positive integer (upper cap) |

## Cross-validation & stopping rule

| argument | default | other options |
|---|---|---|
| `n.folds` | `10` | integer ≥ 2 (commonly 5 or 10) |
| `prev.stratify` | `TRUE` | `FALSE` (bernoulli presence/absence only) |
| `tolerance.method` | `"auto"` | `"fixed"` (only these two — else error) |
| `tolerance` | `0.001` | positive number (relative if `"auto"`, absolute if `"fixed"`) |

## Output / diagnostics — logical `TRUE`/`FALSE`

| argument | default | | argument | default |
|---|---|---|---|---|
| `plot.main` | `TRUE` | | `keep.fold.models` | `FALSE` |
| `plot.folds` | `FALSE` | | `keep.fold.vector` | `FALSE` |
| `verbose` | `TRUE` | | `keep.fold.fit` | `FALSE` |
| `silent` | `FALSE` | | | |

## Pass-through `...` → `gbm::gbm()`

| argument | default | note |
|---|---|---|
| `n.minobsinnode` | `10` | min observations per terminal node |
| `keep.data` | — | keep a copy of the data in the object (T/F) |
| *(other `gbm` args)* | | forwarded to the underlying engine |

---

**The knobs that matter for SDM tuning:** `tree.complexity`, `learning.rate`, `bag.fraction`,
`n.folds`, `family`, and `site.weights`. Everything else is usually left at defaults or is
output/bookkeeping.
