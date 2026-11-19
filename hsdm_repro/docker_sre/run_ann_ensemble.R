# Does ensemble-averaging make ANN reproducible across environments?
# Fit N nnets with different seeds, average the predictions.
lib <- Sys.getenv("EXTRA_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
library(nnet)
args <- commandArgs(trailingOnly = TRUE); tag <- if (length(args)>=1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work"); setwd(file.path(work, "docker_sre"))
d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3","bio7","bio11","bio12"); X <- d[, p]; y <- d$VulpesVulpes

N <- 15
preds <- sapply(1:N, function(s) {
  set.seed(s)
  nn <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = 200, trace = FALSE)
  as.numeric(predict(nn, X))
})
ens <- rowMeans(preds)
write.csv(data.frame(ensemble = ens), paste0("out_annens_", tag, ".csv"), row.names = FALSE)
cat("ensemble of", N, "under", R.version.string, "| nnet", as.character(packageVersion("nnet")),
    "( tag", tag, ")  mean =", round(mean(ens), 4), "\n")
