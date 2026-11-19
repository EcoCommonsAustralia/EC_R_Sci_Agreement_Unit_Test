# Run the book's GBM (§12.3) under a given R version and save predictions.
# Config verbatim: bernoulli, n.trees=10000, interaction.depth=3, shrinkage=0.01,
# bag.fraction=0.5, cv.folds=10. Book sets no seed; we add set.seed(555) so each
# run is internally reproducible and the cross-version comparison is well-defined.
args <- commandArgs(trailingOnly = TRUE)
tag  <- if (length(args) >= 1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work")
extra_lib <- Sys.getenv("EXTRA_LIB", "")
if (nzchar(extra_lib)) .libPaths(c(extra_lib, .libPaths()))
library(gbm)
setwd(file.path(work, "docker_sre"))

d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3", "bio7", "bio11", "bio12"); X <- d[, p]; y <- d$VulpesVulpes

set.seed(555)
GBM.mod <- gbm(VulpesVulpes ~ bio3 + bio7 + bio11 + bio12, data = d,
               distribution = "bernoulli", n.trees = 10000, interaction.depth = 3,
               shrinkage = 0.01, bag.fraction = 0.5, cv.folds = 10, n.cores = 1)
perf <- gbm.perf(GBM.mod, method = "cv", plot.it = FALSE)
pred <- data.frame(gbm = predict(GBM.mod, X, type = "response", n.trees = perf))
write.csv(pred, paste0("out_gbm_", tag, ".csv"), row.names = FALSE)

cat("=== GBM under:", R.version.string, "| gbm", as.character(packageVersion("gbm")),
    "( tag =", tag, ") ===\n")
cat("optimal trees:", perf, "| pred range:", round(range(pred$gbm), 4),
    "| mean:", round(mean(pred$gbm), 4), "\n")
cat("wrote out_gbm_", tag, ".csv\n", sep = "")
