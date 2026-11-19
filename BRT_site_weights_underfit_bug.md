# EcoCommons BRT (`EC_modelling_brt`) — `site.weights = NULL` causes severe under-fitting

**Status:** bug found and fixed via the BRT scientific-agreement unit test
**Component:** `R/EC_modelling_brt.R` / `EC_options_brt()` (EcoCommons R package)
**Severity:** HIGH — silently affects **every** BRT job on the platform, not just this
test case. Each run stops at the initial `n_trees` (default 50) and produces a
severely under-fit, poorly-calibrated model. The fit "succeeds" with no error or
warning, so it is invisible without a benchmark.

## Summary

`EC_options_brt()` hardcodes `brt.site.weights = NULL`, and `EC_modelling_brt()`
passes that straight to `dismo::gbm.step(site.weights = NULL, ...)`. `gbm.step()`
uses `site.weights` when computing the **total deviance** that drives its stopping
rule; dismo's default is `rep(1, nrow(data))`. With `NULL`, the total deviance
evaluates to **0**, the tolerance collapses to 0, and the model **stops at the
initial `n.trees`** instead of growing to the cross-validated optimum.

This is **data- and parameter-independent**: the deviance is forced to 0 regardless
of the dataset or the algorithm settings, so `gbm.step`'s cross-validation
tree-number search — the entire reason to use `gbm.step` over plain `gbm` — never
runs. `best.trees` simply equals whatever `n_trees` is set to, and `max_trees`,
`tolerance_method`, and `tolerance_value` are inert. **Every BRT model produced by
the platform is affected.**

Observed first on the *Anguilla australis* BRT tutorial data (Elith et al. 2008),
then confirmed against the platform's own default configuration.

## The bug is `x * NULL` → `numeric(0)` → 0

`calc.deviance()` computes `-2 * sum(deviance.contribs * weights)`. Its default
`weights = rep(1, n)` only applies when the argument is *missing* — passing `NULL`
explicitly overrides it. In R, `contribs * NULL` returns a length-0 vector and
`sum(numeric(0))` is `0`, so every deviance evaluates to exactly 0. With
`tolerance_method = "auto"`, `tolerance = 0.001 * 0 = 0`, and the step loop exits on
its first check (`0 improvement > 0 tolerance` is FALSE).

## Visualisation

![BRT under-fit: gbm.step stops at n_trees and predictions collapse to the base rate](brt_underfit_figure.png)

**Panel A** — with `site.weights = NULL` (red) every deviance is forced to 0, so
`gbm.step` sees nothing to gain and stops at the initial 50 trees. With unit weights
(green) the real CV holdout-deviance curve descends and the model grows to its
optimum (~1550 trees). **Panel B** — the consequence: the 50-tree model's predictions
are squished into a narrow band around the base rate (~0.21), while the fixed model
spreads across the full 0–1 range, actually discriminating suitable from unsuitable
sites. (Platform defaults: `tree_complexity=1, learning_rate=0.01, bag_fraction=0.75`;
*Anguilla australis* data.)

## Evidence

Identical 824-row training matrix, identical parameters (`tree.complexity=5,
learning.rate=0.005, bag.fraction=0.5, family="bernoulli", n.folds=10, seed=0`).
Only `site.weights` changes:

| `site.weights` | `var.monotone` | `best.trees` | outcome |
|----------------|----------------|--------------|---------|
| `NULL` (EcoCommons) | `rep(0, p)` | **50** | under-fit, `total mean deviance = 0` |
| `NULL` (EcoCommons) | `NULL` | **50** | under-fit |
| `rep(1, n)` (default) | `NULL` | 650 | healthy |
| `rep(1, n)` (default) | `rep(0, p)` | 650 | healthy |

`site.weights = NULL` is the sole cause; `var.monotone = NULL` is harmless.
(Earlier hypotheses — RNG/seed sensitivity, presence-first row ordering — were
ruled out: both original and presence-first order give 650 trees when
`site.weights` is correct.)

### Confirmation against the platform default configuration

Using the platform's own BRT defaults (`tree_complexity=1, learning_rate=0.01,
bag_fraction=0.75, n_folds=10, tolerance_method="auto", tolerance_value=0.001`) on
the 824-row Anguilla data, varying only `n_trees`:

| `site.weights` | `n_trees` setting | `best.trees` fitted |
|----------------|-------------------|---------------------|
| `NULL` (current) | 50  | **50**   |
| `NULL` (current) | 100 | **100**  |
| `NULL` (current) | 200 | **200**  |
| `rep(1, n)` (fixed) | 50 | **1550** |

With the bug, `best.trees` tracks `n_trees` exactly — proof that the CV optimisation
is completely bypassed. With the fix, the same defaults find the true optimum (1550).

## Effect on scientific agreement (Anguilla BRT vs reference dismo)

| variant | before fix | after fix |
|---------|-----------|-----------|
| 11 continuous predictors | 50 trees, pearson 0.923 | **650 trees, pearson 0.985** |
| 12 predictors (+ categorical `Method`) | 50 trees, pearson 0.589 | **800 trees, pearson 0.990** |

The under-fit is especially damaging when a strong predictor (`Method`) is present:
the shallow 50-tree model cannot express its effect, dragging correlation to 0.589.
With correct weights, agreement is ~0.99 in both cases.

## Fix

In `EC_modelling_brt()`, default `site.weights` to unit weights when none are
supplied (matching dismo's own default), immediately before the `gbm.step()` call:

```r
site_weights <- model_options_brt$brt.site.weights
if (is.null(site_weights)) {
  site_weights <- rep(1, nrow(brt.data))
}
# ... gbm.step(..., site.weights = site_weights, ...)
```

Equivalently, `EC_options_brt()` could stop hardcoding `brt.site.weights = NULL`.

A second, smaller change was made alongside it: reseed (`EC_set_seed`) immediately
before the fit so the CV fold split is reproducible from `random_seed` and not
dependent on upstream RNG consumption. This is defensive good practice; it is not
the root cause (with correct `site.weights` the fit is healthy regardless).

## Recommendation

Ship the `site.weights` fix to the EcoCommons platform, not just the test suite.
Because the bug affects every BRT job and is invisible (no error/warning), all BRT
models produced to date are under-fit to `n_trees` trees. After the fix, previously
run BRT models would benefit from re-running. Consider also surfacing the fitted
`best.trees` in the run outputs so a future regression of this kind is visible to
users.

## Verification

- New BRT block in `tests/testthat/test-sdm_projection_agreement.R` asserts
  continuous correlation ≥ 0.95 (now achieves 0.985) — it guards this fix.
- Existing `tests/testthat/test-EC_modelling_brt.R`: PASS 101, no regressions.
- Full agreement suite (Maxent/Bioclim/GLM/RF/BRT): PASS, no regressions.

## Reproduction

- `tests/testthat/input_files/sdm_projection_agreement/generate_anguilla_input.R`
- `tests/testthat/input_files/sdm_projection_agreement/generate_anguilla_benchmark.R`
- `tests/testthat/test-sdm_projection_agreement.R` — the BRT test block
