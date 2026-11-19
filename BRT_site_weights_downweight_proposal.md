# Proposal: default `site.weights` to background down-weighting for presence–background BRT

**Status:** proposal (follows the shipped `site.weights = NULL` under-fitting fix)
**Component:** `R/EC_modelling_brt.R` (EcoCommons R package)
**Type:** internal default change — **no UI change, no new configuration, no schema change**
**Severity:** MEDIUM — affects probability *calibration* (not ranking) of every presence–background BRT job.

## Summary

EcoCommons BRT currently defaults `site.weights` to **unit weights** (`rep(1, n)`) — the fix
that resolved the earlier under-fitting bug ([[BRT_site_weights_underfit_bug]]). That fix
restored correct model *fitting*, but with unit weights on presence–background data the fitted
probabilities are **compressed toward the base rate** (species prevalence), because the model
"sees" the true, very low prevalence of presences among background points.

The established SDM convention for presence–background boosted regression trees (Elith,
Leathwick & Hastie 2008; Valavi et al. 2021) is to **down-weight the background** so that the
total background weight equals the total presence weight:

```r
site.weights <- ifelse(pa == 1, 1, prNum / bgNum)   # prNum, bgNum = #presences, #background
```

This proposal is to make that the internal default for the **presence–background** case. It can
be done entirely inside the existing `is.null(site.weights)` branch of `EC_modelling_brt()` —
**no user-facing change of any kind.**

## Motivation — the calibration gap (evidence)

A cross-implementation agreement test was added comparing EcoCommons BRT against an independent
reference built with Valavi et al. (2021)'s exact `dismo::gbm.step` config (down-weighted
background), on the `nsw14` NCEAS species (315 presences + background, real NSW rasters). Both
sides use the **same engine, same data, same seed**; the only material difference is the
weighting.

| metric | value | interpretation |
|--------|-------|----------------|
| **Spearman** (rank) | **0.966** | spatial suitability pattern agrees almost perfectly |
| **Pearson** (magnitude) | **0.667** | probability *scales* differ substantially |

Prediction distributions over the projection grid:

| | mean | sd | range |
|---|------|----|-------|
| EcoCommons BRT (unit weights) | **0.028** | 0.068 | 0.00–0.89 |
| Valavi BRT (down-weighted)    | **0.223** | 0.261 | 0.02–0.90 |

EcoCommons' probabilities sit squished around the base rate (~0.03 = 256/8190), while the
down-weighted reference spreads across the full range. **The two rank every cell the same way;
they place those ranks on different probability scales.** Down-weighting produces the
better-calibrated, conventional presence–background output.

## Proposed change

Inside `EC_modelling_brt()`, at the existing default-weight branch (currently
`R/EC_modelling_brt.R:74–77`), replace the unit-weight default with a **presence–background
down-weighting default**, guarded so that presence–**true-absence** data keeps unit weights:

```r
site_weights <- model_options_brt$brt.site.weights
if (is.null(site_weights)) {
  sp        <- model_compute@data.species          # 1 = presence, 0 = true absence, NA = background
  n_pres    <- sum(sp == 1, na.rm = TRUE)
  n_bg      <- sum(is.na(sp))                       # pseudo-absence / background
  n_trueabs <- sum(sp == 0, na.rm = TRUE)

  if (n_trueabs == 0 && n_bg > 0) {
    # Presence-background: down-weight background so total background weight
    # equals total presence weight (Elith et al. 2008; Valavi et al. 2021).
    site_weights <- ifelse(brt.data$pa == 1, 1, n_pres / n_bg)
  } else {
    # Presence-absence (real absences present): keep unit weights and rely on
    # prev.stratify for the fold split.
    site_weights <- rep(1, nrow(brt.data))
  }
}
```

Everything needed is already available: `brt.data$pa` (built at line 60) and
`model_compute@data.species` (used at lines 46/52 to split occurrence vs absence). Nothing is
read from `EC.params`, so **no JSON field, no UI control, and no change to `EC_options_brt()`**
is required — `brt.site.weights` stays `NULL` and continues to mean "compute the default."

## Why the guard matters

Down-weighting is the correct convention for presence–**background** data, where the "0"s are
sampled pseudo-absences, not observations. For presence–**true-absence** data (real surveyed
absences), the negatives are genuine observations and should not be discounted; there,
`prev.stratify` already balances the cross-validation folds. EcoCommons can distinguish the two
cases with no extra input — background rows arrive as `NA` in `model_compute@data.species`,
true absences as `0` — so the correct scheme is selected automatically per job.

## Scope & impact

- **Presence–background jobs:** probabilities become spread/calibrated instead of compressed;
  `best.trees` and the fitted model change. Ranking (and therefore thresholded maps, AUC, and
  variable importance ordering) is essentially unchanged.
- **Presence–absence jobs:** unchanged (guarded to unit weights).
- **Backward compatibility:** output values for presence–background jobs will differ from
  previous runs. This is a deliberate, one-time calibration improvement, not a regression.

## Risks / considerations

- **Silent behaviour change.** As with the original fix, there is no user-visible signal.
  Recommend surfacing the fitted `best.trees` and the weighting scheme used
  (`"unit"` / `"background-downweighted"`) in the run outputs so the behaviour is auditable.
- **Very small presence counts.** `n_pres / n_bg` can make each background point's weight tiny;
  `gbm.step` handles this (it is the standard scheme), but pathological cases (e.g. `n_pres` in
  single digits) should be smoke-tested.

## Verification plan

1. **New cross-implementation test already in place** — `test-sdm_projection_agreement.R`
   ("BRT nsw14 projection agrees with Valavi reference"). With this change, EcoCommons vs the
   down-weighted Valavi benchmark should move from **Pearson ≈ 0.67 → ≈ 1.0** (Spearman stays
   ~0.97). This directly confirms the calibration gap closes.
2. **Guard the existing Anguilla BRT test** — it uses presence + provided absence. Confirm the
   guard keeps it on unit weights (no true-absence-count of zero → the else branch), so its
   ≥ 0.95 correlation is unaffected.
3. **Full `test-EC_modelling_brt.R` + agreement suite** — confirm no regressions.

## Recommendation

Adopt the down-weighting default for the presence–background case. It is a minimal, self-
contained change (no UI, no config, no schema), it aligns EcoCommons BRT with the standard SDM
convention and with the Valavi/NCEAS reference, and it measurably improves probability
calibration while leaving spatial ranking — and presence–absence jobs — untouched. Pair it with
surfacing the fitted `best.trees` / weighting scheme in outputs so the change is transparent.

## References

- Elith, J., Leathwick, J.R. & Hastie, T. (2008) A working guide to boosted regression trees.
  *Journal of Animal Ecology* 77, 802–813.
- Valavi, R., Guillera-Arroita, G., Lahoz-Monfort, J.J. & Elith, J. (2021) Predictive
  performance of presence-only species distribution models: a benchmark study with reproducible
  code. *Ecological Monographs*.
- Companion: [[BRT_site_weights_underfit_bug]] — the prior `site.weights = NULL` fix.
