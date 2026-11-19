# Make biomod2 `filter.raster` (one record per grid cell) explicit and user-configurable

**Type:** improvement (plus a fix already made for geoIDW / voronoiHull)
**Component:** `ecocommons` R package — `EC_format_biomod2()`; `sdm-function` toolkit scripts; `bccvl-job-composer`
**Suggested labels:** `enhancement`, `sdm`, `science`

## Summary

`EC_format_biomod2()` calls `biomod2::BIOMOD_FormatingData()` with `filter.raster = TRUE` hard-coded.
This silently keeps only the first occurrence/absence record in each raster cell for every algorithm
that goes through it. Users can't see or change this, and it isn't controlled by the existing
`removeduplicates` parameter, which only reaches MaxEnt.

- For **geoIDW and voronoiHull** the thinning is wrong (they model coordinates, not environmental
  values). This is **fixed** in the working branch: they now format with `filter.raster = FALSE`.
- For the **environmental models** thinning is a defensible choice, but it should be a visible,
  documented option. This issue proposes adding a user-facing on/off setting.

## Current behaviour

`R/EC_format_biomod2.R`:

```r
myBiomodData <- biomod2::BIOMOD_FormatingData(
  ...,
  na.rm = TRUE,
  filter.raster = TRUE
)
```

biomod2 reports this at run time:

```
!!! Some data are located in the same raster cell.
    Only the first data in each cell will be kept as `filter.raster = TRUE`.
```

### Algorithms affected

Every algorithm whose toolkit script calls `EC_format_biomod2()` and takes its training points from the
result (15): ANN, bioclim, BRT, CTA, FDA, GAM, GBM, GLM, MARS, RF, SRE, geoIDW, voronoiHull,
range bagging, Climatch.

Not affected: MaxEnt, geoDist, convHull, circles (they don't use `EC_format_biomod2()`).

## Background and evidence

### Where it came from

- `filter.raster = TRUE` (together with a no-op `na.rm = TRUE`) was added in commit `7feb525`
  (4 March 2023), titled "general linting and formatting in progress". Before that the call used
  biomod2's defaults. No commit message, code comment or changelog entry gives a reason.
- biomod2's own default is `filter.raster = FALSE` in both versions we use (checked with
  `formals(biomod2::BIOMOD_FormatingData)`):

  | | biomod2 4.2.2 (CI image) | biomod2 4.3-4-5 |
  |---|---|---|
  | `filter.raster` | `FALSE` | `FALSE` |
  | `na.rm` | `TRUE` | `TRUE` |

- The JSON parameter `removeduplicates` does **not** control this; it is only passed to maxent.jar.

### What the reference implementations do

None of our sci-agreement references thins records this way:

| Sci test | Reference | Thins to one record per cell? |
|---|---|---|
| Geographic models (geoDist, convHull, circles, geoIDW, voronoiHull) | Hijmans & Elith, *SDM with R*, Ch. 13 | No |
| Bradypus bioclim / GLM / RF | Hijmans & Elith, Ch. 9–10 | No |
| nsw14 GLM / GAM / MARS / RF / BRT / MaxEnt | Valavi et al. (2021) | No — their code uses all presences and sets `removeDuplicates = FALSE` for MaxEnt |
| HSDM *Vulpes* (9 biomod2 algorithms) | Guisan, Thuiller & Zimmermann (2017) | n/a — one record per cell by construction |
| Anguilla BRT | dismo BRT tutorial (Elith et al. 2008) | No |
| Bradypus MaxEnt | Maxent 3.4.4 tutorial | Yes, but via maxent.jar's own "remove duplicates" setting |

Note: our nsw14 benchmarks were deliberately built on thinned data to match EcoCommons
(`generate_nsw14_valavi_benchmarks.R`, step "dedup one-per-cell (matches EcoCommons filter.raster)").

### Records removed in the sci-test fixtures

| Fixture | Used by | With `filter.raster = TRUE` |
|---|---|---|
| Bradypus (`bradypus.csv`) | bioclim, GLM, RF | 116 → 94 presences |
| nsw14 | GLM, GAM, MARS, RF, BRT | 315 → 256 presences, 9,999 → 7,934 absences |
| Book Ch. 13 training points | geoIDW, voronoiHull | 93 → 77 presences, 375 → 373 absences |
| Anguilla | BRT | none |
| *Vulpes* | 9 biomod2 algorithms | none |

## Impact on the sci-agreement tests: filter on vs off

Full `test-sdm_projection_agreement.R` (24 tests) run twice in the CI image
`ec-rpkg-ci-test-env:1.2.0` (R 4.2.2, biomod2 4.2.2), once as shipped and once with
`filter.raster = FALSE` patched into `EC_format_biomod2()` in memory. Pearson correlation with each
test's benchmark:

| Test | Filter on (current) | Filter off | Change |
|---|---|---|---|
| Bradypus bioclim | 0.980 | 0.993 | better |
| Bradypus GLM | 1.000 | 1.000 | none |
| Bradypus RF | 0.998 | 0.998 | none |
| Bradypus MaxEnt | 0.987 | 0.987 | none (doesn't use the filter) |
| Anguilla BRT | 0.985 | 0.985 | none (no shared cells) |
| nsw14 GLM | 0.975 | 0.975 | negligible |
| nsw14 GAM | 1.000 | 0.996 | worse |
| nsw14 MaxEnt | 0.989 | 0.989 | none (doesn't use the filter) |
| nsw14 RF | 0.985 | 0.957 | worse (threshold 0.95) |
| nsw14 MARS | 1.000 | 0.990 | worse |
| nsw14 BRT | 1.000 | 0.992 | worse |
| *Vulpes* SRE / FDA / ANN / GBM / GLM / GAM / MARS / CTA | 1.000 / 0.999 / 0.997 / 0.999 / 1.000 / 1.000 / 1.000 / 1.000 | same | none (no shared cells) |
| geoDist / convHull / circles | 1.000 / 1.000 / 1.000 | same | none (don't use the filter) |
| geoIDW | 0.992 | 1.000 | better (now fixed, see below) |
| voronoiHull | 0.998 | 1.000 | better (now fixed, see below) |

**All 24 tests pass in both runs.** The nsw14 drops are expected: those
benchmarks were built on thinned data. Bradypus GLM and RF are unchanged despite 94 → 116 presences;
the origin of those two benchmarks isn't recorded and is worth checking.

## Already done: geoIDW and voronoiHull no longer thinned

geoIDW and voronoiHull go through `EC_format_biomod2()` only because it is EcoCommons' sole
pseudo-absence generator (`dataset$absen` holds user-supplied absences only). Their surfaces are
built from the coordinates, so two records in one cell are two distinct locations and thinning
changes the model.

Changes (uncommitted, to go in one MR with the book-anchored geographic tests):

- `R/EC_format_biomod2.R`: new argument `filter.raster = TRUE` (default keeps current behaviour),
  passed to biomod2; `man/EC_format_biomod2.Rd` updated.
- `inst/EcoCommons_source.R`: passes `filter.raster = FALSE` for `geoidw` / `voronoihull`.
- `sdm-function`: `src/content/toolkit/geoidw/geoidw.R` and
  `src/content/toolkit/voronoihull/voronoihull.R` pass `filter.raster = FALSE`.
- Tests: new unit test in `tests/testthat/test-EC_format_biomod2.R` (two presences in one cell →
  3 kept with `TRUE`, 4 with `FALSE`); geographic agreement thresholds raised from 0.98 to 0.999.

Result in the CI image: geoIDW and voronoiHull agree with their benchmarks at **Pearson 1.000**
(previously 0.992 / 0.998).

**Deployment order:** release the `ecocommons` package with the new argument **before** deploying the
`sdm-function` change. With an older package, geoIDW / voronoiHull jobs would fail with
`unused argument (filter.raster = FALSE)`.

## Proposal: user-facing on/off option for the environmental models

Add a job setting, e.g. **"Keep only one record per grid cell"**, default **on** (current behaviour).

Recommended: a **shared job-level setting** on the composer's data/absences step, like `pa_ratio`,
so every algorithm in an experiment (and any ensemble) is trained on the same records.

| Layer | Change |
|---|---|
| `bccvl-job-composer` | Switch in `components/SDMConfigAbsences.tsx`; default in `pages/sdm/index.tsx`; type in `interfaces/InternalJobConfig.d.ts`; field in `schemas/sdm/<algo>.json` for the 15 algorithms |
| `sdm-function` | Field in `src/docs/<algo>.json` (imported as the platform schema); pass `filter.raster = EC.params$<name>` in the 15 toolkit `<algo>.R` scripts (geoIDW / voronoiHull keep `FALSE`) |
| `ecocommons` | Nothing beyond the new argument above |

No change is needed in `func_utils` `prepare_inputs`: plain parameters pass through to `params.json`.

### Open questions

1. **Name**: reuse `removeduplicates` (one switch for MaxEnt too, but it changes MaxEnt's existing
   per-algorithm setting to a shared one) or a new name such as `filter_raster`?
2. **Default**: keep `TRUE` (no change for users) or follow biomod2 and the references (`FALSE`)?
   Changing the default would require regenerating the nsw14 benchmarks without the dedup step.
3. **Job API**: confirm the service between the composer and `sdm-function` passes a new job-level
   field through, as it does for `pa_ratio`.

## Acceptance criteria

- [ ] `EC_format_biomod2(filter.raster = )` merged and released; unit test passes in CI.
- [ ] geoIDW / voronoiHull toolkit scripts pass `filter.raster = FALSE`; deployed after the package release.
- [ ] Geographic sci-agreement tests pass at Pearson ≥ 0.999.
- [ ] (Follow-up) User option exposed in the job composer, carried through `sdm-function`, documented,
      and default agreed.
- [ ] (Follow-up) If the default changes, nsw14 benchmarks regenerated and all sci tests passing.
