library(dismo)
library(raster)
library(terra)

base_dir <- "algo_scientific_check_test/benchmark_input_data"
dir.create(file.path(base_dir, "occurrence"),       recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_dir, "background"),       recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base_dir, "predictors"),       recursive = TRUE, showWarnings = FALSE)
dir.create("algo_scientific_check_test/gbm_anguilla-data/Anguilla_grids", recursive = TRUE, showWarnings = FALSE)

# ── 1. Bradypus occurrence ────────────────────────────────────────────────────
src_csv <- paste(system.file(package = "dismo"), "/ex/bradypus.csv", sep = "")
file.copy(src_csv, file.path(base_dir, "occurrence", "bradypus.csv"))

# ── 2. Predictor rasters (.grd / .gri — original dismo format) ───────────────
grd_files <- list.files(
  path       = paste(system.file(package = "dismo"), "/ex", sep = ""),
  pattern    = "\\.(grd|gri)$",
  full.names = TRUE
)
file.copy(grd_files, file.path(base_dir, "predictors", basename(grd_files)))

# ── 3. Background points — Part 3 (500 pts, seed = 0) ────────────────────────
files      <- list.files(paste(system.file(package = "dismo"), "/ex", sep = ""),
                         pattern = "grd", full.names = TRUE)
predictors <- stack(files)
set.seed(0)
backgr <- randomPoints(predictors, 500)
backgr_df <- as.data.frame(backgr)
colnames(backgr_df) <- c("lon", "lat")
write.csv(backgr_df,
          file.path(base_dir, "background", "background_500_seed0.csv"),
          row.names = FALSE)

# ── 4. Background points — Part 4 CV (1000 pts within ext, seed = 0) ─────────
pred_nf <- dropLayer(predictors, "biome")
ext     <- extent(-90, -32, -33, 23)
set.seed(0)
backg <- randomPoints(pred_nf, n = 1000, ext = ext, extf = 1.25)
backg_df <- as.data.frame(backg)
colnames(backg_df) <- c("lon", "lat")
write.csv(backg_df,
          file.path(base_dir, "background", "background_cv_1000_seed0.csv"),
          row.names = FALSE)

# ── 5. Anguilla data ──────────────────────────────────────────────────────────
data(Anguilla_train)
data(Anguilla_test)
data(Anguilla_grids)

write.csv(Anguilla_train,
          "algo_scientific_check_test/gbm_anguilla-data/Anguilla_train.csv",
          row.names = FALSE)
write.csv(Anguilla_test,
          "algo_scientific_check_test/gbm_anguilla-data/Anguilla_test.csv",
          row.names = FALSE)

# Save each layer of Anguilla_grids as a separate .tif
for (lyr in names(Anguilla_grids)) {
  writeRaster(
    Anguilla_grids[[lyr]],
    filename  = file.path("algo_scientific_check_test/gbm_anguilla-data/Anguilla_grids",
                          paste0(lyr, ".tif")),
    format    = "GTiff",
    overwrite = TRUE
  )
}

message("Done — all benchmark input data saved.")
