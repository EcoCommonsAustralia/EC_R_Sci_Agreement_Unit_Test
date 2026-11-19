# Benchmark reference predictions for the Chapter 13 "Geographic models" from
# Hijmans & Elith, "Species distribution modeling with R" (the dismo vignette).
# Spatial-only models (predict from location/distance, not environment):
#   geoDist, convHull, circles, geoIDW, voronoiHull.
#
# GOAL: 100% reproduce the book's reported ModelEvaluation numbers (7 decimals).
# Two requirements to match the book bit-for-bit:
#   (1) RNGkind(sample.kind="Rounding") — the book predates R 3.6's sample() change.
#   (2) Replay the book's exact RNG stream so pres_train / back_train match.
#       - Block A stream (set.seed(0) -> randomPoints(500) -> 2x rnorm(50) ->
#         sample(616,462) -> kfold(pres,5) -> sample(116,29) -> sample(500,125))
#         yields `back_train` (used by geoIDW / voronoiHull).
#       - Block B stream (set.seed(0) -> randomPoints(500) -> kfold(bradypus,5) ->
#         randomPoints(1000,ext) -> kfold(backg,5)) yields pres_train/pres_test/backg_test.
#
# Book target values:
#   geoDist   AUC 0.9006522  cor 0.4197574
#   convHull  AUC 0.7490217  cor 0.3036379
#   circles   AUC 0.8547826  cor 0.5103540
#   geoIDW    AUC 0.8893478  cor 0.5354838
#   voronoiHull AUC 0.5  cor NA (degenerate; see note below)

suppressPackageStartupMessages({library(dismo); library(raster)})
RNGkind(sample.kind = "Rounding")

files      <- list.files(paste0(system.file(package="dismo"), "/ex"),
                         pattern="grd$", full.names=TRUE)
predictors <- stack(files)
file       <- paste(system.file(package="dismo"), "/ex/bradypus.csv", sep="")
bradypus   <- read.table(file, header=TRUE, sep=",")[,-1]
pred_nf    <- dropLayer(predictors, 'biome')

## ---- Block A stream: recover back_train (for geoIDW / voronoiHull) ----------
set.seed(0)
backgr   <- randomPoints(predictors, 500)
presvals <- extract(predictors, bradypus)
absvals  <- extract(predictors, backgr)
pb       <- c(rep(1, nrow(presvals)), rep(0, nrow(absvals)))
sdmdata  <- data.frame(cbind(pb, rbind(presvals, absvals)))
sdmdata[,'biome'] <- as.factor(sdmdata[,'biome'])
p <- rnorm(50, mean=0.7, sd=0.3)     # evaluate() demo (consumes RNG)
a <- rnorm(50, mean=0.4, sd=0.4)     # evaluate() demo (consumes RNG)
samp  <- sample(nrow(sdmdata), round(0.75 * nrow(sdmdata)))
pres  <- sdmdata[sdmdata[,1] == 1, 2:9]
group <- kfold(pres, 5)
nr <- nrow(bradypus); s <- sample(nr, 0.25 * nr)          # presence split (discarded)
nr <- nrow(backgr);   s <- sample(nr, 0.25 * nr)          # background split
back_train <- backgr[-s, ]

## ---- Block B stream: pres_train / pres_test / backg_test -------------------
set.seed(0)
backgr <- randomPoints(predictors, 500)
group  <- kfold(bradypus, 5)
pres_train <- bradypus[group != 1, ]
pres_test  <- bradypus[group == 1, ]
ext    <- extent(-90, -32, -33, 23)
backg  <- randomPoints(pred_nf, n=1000, ext=ext, extf=1.25)
colnames(backg) <- c('lon','lat')
group  <- kfold(backg, 5)
backg_train <- backg[group != 1, ]
backg_test  <- backg[group == 1, ]

## ---- Prediction mask (book's seamask) & output helper ----------------------
seamask <- crop(predictors[[1]], ext)
outdir  <- "algo_scientific_check_test/benchmark_predictions"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

emit <- function(model, name, book_auc, book_cor) {
  pr <- predict(seamask, model, mask = TRUE)
  writeRaster(pr, file.path(outdir, sprintf("bradypus_variegatus_%s.tif", name)),
              overwrite = TRUE)
  e <- evaluate(model, p = pres_test, a = backg_test)
  cat(sprintf("%-12s AUC=%.7f cor=%-11s  book: AUC=%.7f cor=%s\n",
              name, e@auc, format(e@cor), book_auc, book_cor))
  invisible(e)
}

cat("=== Chapter 13 Geographic models — dismo", as.character(packageVersion("dismo")),
    "(RNG=Rounding) ===\n")
emit(geoDist(pres_train, lonlat=TRUE),  "geodist",  0.9006522, "0.4197574")
emit(convHull(pres_train, lonlat=TRUE), "convhull", 0.7490217, "0.3036379")
emit(circles(pres_train,  lonlat=TRUE), "circles",  0.8547826, "0.5103540")
emit(geoIDW(p=pres_train, a=data.frame(back_train)), "geoidw", 0.8893478, "0.5354838")

## voronoiHull: KNOWN LIMITATION - the book's exact 100-point `va` sample cannot
## be replicated. Its sample() call depends on RNG draws consumed earlier in the
## book (maxent's internal randomPoints + runif(10), three randomForest fits,
## ksvm's sigest), and replaying those with current package versions gives a
## different sample (checked 2026-11-19; none matches the book's p.70 map).
## So this benchmark uses the book's method with a different random sample; its
## map differs from the book's. AUC cannot confirm the sample: the result is
## DEGENERATE (AUC exactly 0.5, cor NA/0) for any sample here.
va   <- data.frame(back_train[sample(nrow(back_train), 100), ])
vorm <- voronoiHull(p=pres_train, a=va)
emit(vorm, "voronoihull", 0.5000000, "NA (degenerate)")

cat("\nWrote 5 rasters to", outdir, "\n")
