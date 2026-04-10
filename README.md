# EC_R_Sci_Agreement_Unit_Test

This repository documents the process of building scientific agreement unit tests for SDM (Species Distribution Model) algorithms available on the [EcoCommons Platform](https://www.ecocommons.org.au/). The goal is to produce benchmark prediction rasters from reference implementations and cross-validate them against EcoCommons platform outputs.

---

## Repository structure

```
EC_R_Sci_Agreement_Unit_Test/
│
├── save_benchmark_input_data.R          # One-time script to extract and save all
│                                        # benchmark input data from R packages
│
├── sdm_benchmark_test.qmd               # Main Quarto document: covers Bioclim, GLM,
│                                        # RF, GBM, and Maxent benchmark workflows
│
├── maxent_scientific_test_readme.qmd    # Supplementary Quarto document for Maxent
│                                        # configuration details and comparison
│
├── SpeciesdistributionmodelingwithR.pdf # Reference: Hijmans & Elith (2017) SDM tutorial
│
├── images/                              # Screenshots of Maxent.jar configuration
│   └── clipboard-*.png
│
└── algo_scientific_check_test/          # All test data and outputs (see below)
```

---

## `algo_scientific_check_test/` — data store

```
algo_scientific_check_test/
│
├── benchmark_input_data/                # Frozen input data extracted by
│   │                                    # save_benchmark_input_data.R
│   │
│   ├── occurrence/
│   │   └── bradypus.csv                 # Bradypus variegatus occurrence records
│   │                                    # (lon, lat) from dismo package
│   │
│   ├── background/
│   │   ├── background_500_seed0.csv     # 500 random background points (seed=0),
│   │   │                                # global land area — used in Parts 3 & 4
│   │   └── background_cv_1000_seed0.csv # 1000 background points (seed=0) within
│   │                                    # extent (-90,-32,-33,23) — used in CV splits
│   │
│   └── predictors/                      # WorldClim bioclimatic rasters from dismo
│       ├── bio1.grd / bio1.gri          # Mean annual temperature
│       ├── bio5.grd / bio5.gri          # Max temp of warmest month
│       ├── bio6.grd / bio6.gri          # Min temp of coldest month
│       ├── bio7.grd / bio7.gri          # Temperature annual range
│       ├── bio8.grd / bio8.gri          # Mean temp of wettest quarter
│       ├── bio12.grd / bio12.gri        # Annual precipitation
│       ├── bio16.grd / bio16.gri        # Precipitation of wettest quarter
│       ├── bio17.grd / bio17.gri        # Precipitation of driest quarter
│       └── biome.grd / biome.gri        # WWF terrestrial biome (categorical)
│
├── benchmark_predictions/               # Benchmark prediction rasters produced by
│   │                                    # sdm_benchmark_test.qmd (generated on render)
│   ├── bradypus_variegatus_bioclim.tif
│   ├── bradypus_variegatus_glm_gaussian.tif
│   ├── bradypus_variegatus_rf.tif
│   └── anguilla_australis_gbm.tif
│
├── gbm_anguilla-data/                   # Input data for GBM (Anguilla australis)
│   ├── Anguilla_train.csv               # Training records from dismo package
│   ├── Anguilla_test.csv                # Test records from dismo package
│   └── Anguilla_grids/                  # Spatial predictor rasters for NZ river network
│       ├── SegSumT.tif                  # Segment summer air temperature
│       ├── SegTSeas.tif                 # Segment temperature seasonality
│       ├── SegLowFlow.tif               # Segment low flow index
│       ├── DSDist.tif                   # Distance to coast (downstream)
│       ├── DSMaxSlope.tif               # Maximum downstream slope
│       ├── DSdam.tif                    # Presence of dam downstream
│       ├── USAvgT.tif                   # Upstream average air temperature
│       ├── USRainDays.tif               # Upstream days with rain > 25 mm
│       ├── USSlope.tif                  # Upstream average slope
│       ├── USNative.tif                 # Upstream native forest cover
│       └── LocSed.tif                   # Localised sediment (weighted)
│
└── maxent_tutorial-data_3_4_4/          # Maxent v3.4.4 tutorial data (Bradypus variegatus)
    ├── tutorial-data.zip                # Original tutorial archive
    ├── layers/                          # Environmental layers in both .asc and .tif
    │   ├── cld6190_ann.*                # Cloud cover, annual mean
    │   ├── dtr6190_ann.*                # Diurnal temperature range
    │   ├── ecoreg.*                     # Ecoregion (only categorical layer)
    │   ├── frs6190_ann.*                # Frost days
    │   ├── h_dem.*                      # Elevation (DEM)
    │   ├── pre6190_ann.*                # Annual precipitation
    │   ├── pre6190_l1/l4/l7/l10.*      # Monthly precipitation (Jan/Apr/Jul/Oct)
    │   ├── tmn6190_ann.*                # Annual minimum temperature
    │   ├── tmp6190_ann.*                # Annual mean temperature
    │   ├── tmx6190_ann.*                # Annual maximum temperature
    │   └── vap6190_ann.*                # Vapour pressure
    ├── hotlayers/                       # Duplicate .asc copy of layers (Maxent.jar input)
    └── outputs/                         # Maxent.jar v3.4.4 benchmark outputs
        ├── bradypus_variegatus_avg.tif      # Benchmark: mean cloglog prediction
        ├── bradypus_variegatus_stddev.tif   # Benchmark: std dev across replicates
        └── Proj_current_bradypus.variegatus_maxent_cloglog.tif
                                             # EcoCommons platform output for comparison
```

---

## Workflow

1. **Prepare inputs** — run `save_benchmark_input_data.R` once to extract and freeze all input data from R packages into `algo_scientific_check_test/benchmark_input_data/`.
2. **Generate benchmarks** — render `sdm_benchmark_test.qmd` to fit each algorithm and write prediction rasters to `algo_scientific_check_test/benchmark_predictions/`.
3. **Compare outputs** — Part 5 of `sdm_benchmark_test.qmd` uses `EC_compare_rasters()` to compute correlation, RMSE, MAE, and binary agreement metrics between benchmark and EcoCommons platform predictions.

```bash
quarto render sdm_benchmark_test.qmd
quarto render maxent_scientific_test_readme.qmd
```

---

## Algorithms covered

| Algorithm | Species | Benchmark predictions |
|-----------|---------|----------------------|
| Bioclim | *Bradypus variegatus* | `bradypus_variegatus_bioclim.tif` |
| GLM (Gaussian, identity link) | *Bradypus variegatus* | `bradypus_variegatus_glm_gaussian.tif` |
| Random Forest (regression) | *Bradypus variegatus* | `bradypus_variegatus_rf.tif` |
| GBM / BRT | *Anguilla australis* | `anguilla_australis_gbm.tif` |
| Maxent v3.4.4 (cloglog) | *Bradypus variegatus* | `bradypus_variegatus_avg.tif` |

---

## Key R packages

| Package | Role |
|---------|------|
| `dismo` | SDM functions and example datasets |
| `raster` | RasterStack operations (legacy, used in QMDs) |
| `terra` | Raster I/O and comparison |
| `randomForest` | RF modelling |
| `gbm` | Gradient boosted machines (BRT) |
| `tidyterra` + `ggplot2` | Spatial visualisation |

---

Author: Xiang Zhao, Claude Sonnet 4.6 (Anthropic)
Contact: support@ecocommons.org.au
Date: April 2026
