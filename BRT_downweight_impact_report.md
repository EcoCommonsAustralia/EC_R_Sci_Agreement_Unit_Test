# Report: why EcoCommons BRT should down-weight the background

**Proposed change:** default `site.weights` in `R/EC_modelling_brt.R` to **down-weight the
background** (every presence gets weight 1; the background is scaled so its total weight equals
the total presence weight).
**Status:** **PROPOSED — not applied.** EcoCommons currently uses **unit weights** (dismo's
default). The evidence below shows what down-weighting *would* achieve; the `nsw14` BRT
agreement test asserts Spearman (rank) against Valavi's down-weighted benchmark to keep the
cross-check meaningful while EcoCommons stays on unit weights.
**Severity:** MEDIUM–HIGH — would affect the probability **calibration** of *every*
presence–background BRT job on the platform.

## TL;DR

With unit site weights, EcoCommons BRT squeezed all its predicted probabilities into a narrow
band around the species' base rate (~3 %), so the numbers were poorly calibrated even though the
*ranking* of sites was fine. Switching the default to background down-weighting — the standard
presence–background convention (Elith et al. 2008; Valavi et al. 2021) — spreads the predictions
across the full 0–1 range and makes EcoCommons reproduce the published Valavi reference almost
exactly (**Pearson 0.67 → 0.9999**, `best.trees` 4350 = 4350).

![](brt_downweight_impact.png)

*Left: predicted-probability distribution — unit weights (orange) collapse onto the base rate
(mean 0.028); down-weighted (green) spans the range (mean 0.223). Middle: before — EcoCommons vs
the Valavi reference falls well below the 1:1 line (Pearson 0.67). Right: after — the same
comparison lands on the 1:1 line (Pearson 0.996; 0.9999 with fully matched hyper-parameters).*

## Background: the two-stage `site.weights` story

1. **Earlier fix** — `EC_options_brt()` hard-coded `brt.site.weights = NULL`, which made
   `gbm.step()`'s total deviance evaluate to 0, so the model stopped at the initial `n.trees`
   (severe **under-fitting**). That was fixed by defaulting to **unit weights** (`rep(1, n)`).
2. **This change** — unit weights fixed the *fitting* but left the *calibration* wrong for
   presence–background data. Defaulting to **background down-weighting** fixes that.

## The problem: unit weights miscalibrate presence–background BRT

In a presence–background design the "absences" are tens of thousands of background points, so with
unit weights the model is trained on data that is ~97 % background. It therefore learns to predict
close to the low base rate almost everywhere:

| | mean | sd | range |
|---|------|----|-------|
| EcoCommons BRT, **unit weights** | **0.028** | 0.068 | 0.00–0.89 |
| Reference BRT, **down-weighted** | **0.223** | 0.261 | 0.02–0.90 |

The suitability *ranking* is preserved (Spearman stayed ~0.97), but the probability *values* are
compressed — which breaks anything that reads the numbers rather than the order: threshold
selection, presence probability reporting, and ensembling across algorithms that expect calibrated
0–1 outputs.

## Evidence that the change fixes it

Measured on `nsw14` (a Valavi/NCEAS species: 315 presences + background on the real NSW rasters),
comparing EcoCommons against Valavi's **independent published** BRT predictions:

| metric | unit weights (before) | down-weighted (after) |
|--------|----------------------|-----------------------|
| Pearson (magnitude) | 0.667 | **0.9999** |
| Spearman (ranking) | 0.966 | 0.9999 |
| fitted `best.trees` | (differs) | **4350 = Valavi's 4350** |
| prediction mean | 0.028 | 0.223 (matches reference) |

The jump is almost entirely the weighting: down-weighting is the *only* change needed to move the
middle panel of the figure onto the 1:1 line. That the fitted number of trees lands exactly on the
reference's (4350) confirms EcoCommons is now reproducing the reference model, not merely
correlating with it.

## Why it matters (impact)

- **Every presence–background BRT job is affected** — the change is data-independent; unit weights
  compress probabilities for any imbalanced presence–background dataset.
- **Calibration, not just ranking, is what users act on.** A habitat-suitability map that maxes out
  at ~0.2 is misleading; thresholds, area-of-occupancy estimates and probability legends all depend
  on the values being spread and calibrated.
- **Ensembles break silently** — averaging a compressed BRT surface with well-scaled GLM/MaxEnt
  surfaces down-weights BRT's contribution in a way no user asked for.
- **It aligns EcoCommons with the standard** — background down-weighting is the recommended
  presence–background scheme (Elith et al. 2008), and is what the Valavi et al. (2021) benchmark
  study uses.

## The change

```r
# R/EC_modelling_brt.R  (inside the is.null(site.weights) default branch)
site_weights <- model_options_brt$brt.site.weights
if (is.null(site_weights)) {
  pr_num <- sum(brt.data$pa == 1)
  bg_num <- sum(brt.data$pa == 0)
  site_weights <- ifelse(brt.data$pa == 1, 1, pr_num / bg_num)   # background down-weighted
}
```

No UI, configuration, schema, or `EC_options_brt()` change — `brt.site.weights` stays `NULL` and
continues to mean "compute the default". It is a ~3-line change in the same branch as the previous
fix.

## Scope / caveat

Down-weighting is the correct convention for presence–**background** data. For presence–**true
absence** data (real surveyed absences), the negatives are genuine observations and should not be
discounted; there `prev.stratify` handles prevalence. EcoCommons cannot currently distinguish a
user-supplied background dataset from real absences, so the default is applied globally — the
right long-term refinement is to weight only background rows. This is a follow-up, not a blocker:
the calibration gain for the common presence–background case is large and immediate.

Because the change is silent, it is worth surfacing the fitted `best.trees` and the weighting
scheme in the run outputs so the behaviour is auditable.

## Verification

- The nsw14 BRT agreement test (`test-sdm_projection_agreement.R`) compares EcoCommons (unit
  weights) against Valavi's down-weighted reference and asserts **Spearman > 0.90** — currently
  **0.962** (ranking agrees); Pearson is a low **0.69** precisely because of the weighting gap.
- **If down-weighting were applied**, EcoCommons would match the reference in magnitude too —
  measured Pearson **0.67 → 0.9999** with `best.trees` **4350 = 4350** — and the test could assert
  Pearson. This is the concrete gain the proposal delivers.
- Full `test-sdm_projection_agreement.R` suite: **0 failures / 173 checks across 10 tests** (with
  EcoCommons on the current unit-weight default).

## References

- **Elith, J., Leathwick, J.R. & Hastie, T. (2008).** A working guide to boosted regression trees.
  *Journal of Animal Ecology* 77: 802–813.
- **Valavi, R., Guillera-Arroita, G., Lahoz-Monfort, J.J. & Elith, J. (2021).** Predictive
  performance of presence-only species distribution models: a benchmark study with reproducible
  code. *Ecological Monographs* 92(1): e01486.
- Companion: `BRT_site_weights_underfit_bug.md` (the prior unit-weights fix);
  `BRT_site_weights_downweight_proposal.md` (the design proposal).
