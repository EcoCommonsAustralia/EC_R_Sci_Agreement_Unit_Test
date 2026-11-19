## Reproduce FDA (§11.3) and ANN (§11.4) from Part_3.Rmd
## Habitat Suitability and Distribution Models (Guisan, Thuiller & Zimmermann 2017)
## Species: Vulpes vulpes (red fox); predictors: bio3, bio7, bio11, bio12
## Run from the hsdm/hsdm directory (where the data/ folder lives).

suppressPackageStartupMessages({
  library(biomod2)
  library(mda)
  library(nnet)
  library(raster)
})

set.seed(555)
preds <- c("bio3", "bio7", "bio11", "bio12")

## biomod2 4.x removed level.plot(); minimal grey-scale point-map replacement
level.plot <- function(data, XY, color.gradient = "grey", cex = 0.3,
                       show.scale = FALSE, title = "") {
  rng <- range(data, na.rm = TRUE)
  sc  <- if (diff(rng) > 0) (data - rng[1]) / diff(rng) else rep(0, length(data))
  cols <- grey(1 - sc)  # 0 -> light, 1 -> dark, as in the book
  plot(XY[, 1], XY[, 2], col = cols, pch = 16, cex = cex,
       xlab = "", ylab = "", main = title, asp = 1)
}

## ---- Data ------------------------------------------------------------------
mammals_data <- read.csv("data/tabular/species/mammals_and_bioclim_table.csv", row.names = 1)
X  <- mammals_data[, preds]
XY <- mammals_data[, c("X_WGS84", "Y_WGS84")]
y  <- mammals_data$VulpesVulpes
cat(sprintf("Occurrences: %d presences / %d absences (n=%d)\n",
            sum(y == 1), sum(y == 0), length(y)))

## ---- FDA (§11.3) -----------------------------------------------------------
fda_mod <- fda(VulpesVulpes ~ 1 + bio3 + bio7 + bio11 + bio12,
               data = mammals_data, method = mars)
cat("\n=== FDA confusion matrix (training) ===\n")
print(fda_mod$confusion)
FDA.pred <- predict(fda_mod, X, type = "posterior")[, 2]

## ---- ANN (§11.4) -----------------------------------------------------------
set.seed(555)
nnet.Init <- nnet(X, y, size = 2, rang = 0.1, decay = 5e-4,
                  maxit = 200, trace = FALSE)

set.seed(555)
CV_nnet <- bm_CVnnet(Input = X, Target = y)      # was biomod2:::.CV.nnet in the book
cat("\n=== ANN CV-selected parameters ===\n"); print(CV_nnet)
best_size  <- as.numeric(CV_nnet[1, 1])
best_decay <- as.numeric(CV_nnet[1, 2])

set.seed(555)
nnet.Final <- nnet(X, y, size = best_size, rang = 0.1, decay = best_decay,
                   maxit = 200, trace = FALSE)
nnet.Init.pred  <- predict(nnet.Init,  X)
nnet.Final.pred <- predict(nnet.Final, X)

## ---- Point-based prediction plots (Fig 11.4 & 11.7) ------------------------
png("repro_point_predictions.png", width = 1200, height = 800, res = 110)
par(mfrow = c(2, 2))
level.plot(y,               XY = XY, color.gradient = "grey", cex = 0.3, show.scale = FALSE, title = "Original data")
level.plot(FDA.pred,        XY = XY, color.gradient = "grey", cex = 0.3, show.scale = FALSE, title = "FDA")
level.plot(nnet.Init.pred,  XY = XY, color.gradient = "grey", cex = 0.3, show.scale = FALSE, title = "nnet.Init")
level.plot(nnet.Final.pred, XY = XY, color.gradient = "grey", cex = 0.3, show.scale = FALSE, title = "nnet.Final")
dev.off()

## ---- Continuous raster PROJECTION (the extra step) -------------------------
load_stack <- function(dir) {
  s <- stack(file.path(dir, paste0(preds, ".grd")))
  names(s) <- preds
  s
}
cur <- load_stack("data/raster/bioclim/current/grd")
fut <- load_stack("data/raster/bioclim/future/grd")

fda_fun <- function(model, data) predict(model, data, type = "posterior")[, 2]

fda_cur  <- raster::predict(cur, fda_mod,    fun = fda_fun)
fda_fut  <- raster::predict(fut, fda_mod,    fun = fda_fun)
nnet_cur <- raster::predict(cur, nnet.Final)
nnet_fut <- raster::predict(fut, nnet.Final)

png("repro_raster_projections.png", width = 1200, height = 800, res = 110)
par(mfrow = c(2, 2))
plot(fda_cur,  main = "FDA - current",  zlim = c(0, 1))
plot(fda_fut,  main = "FDA - future",   zlim = c(0, 1))
plot(nnet_cur, main = "ANN - current",  zlim = c(0, 1))
plot(nnet_fut, main = "ANN - future",   zlim = c(0, 1))
dev.off()

cat("\nDone. Wrote repro_point_predictions.png and repro_raster_projections.png\n")
cat(sprintf("FDA current suitability range:  %.3f - %.3f\n", cellStats(fda_cur, "min"),  cellStats(fda_cur, "max")))
cat(sprintf("ANN current suitability range:  %.3f - %.3f\n", cellStats(nnet_cur, "min"), cellStats(nnet_cur, "max")))
