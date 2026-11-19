# Run the book's ANN (nnet) fits under a given R version and save predictions.
# The CV step (biomod2:::.CV.nnet) selects size=6, decay=0.001; we hold those fixed
# so this isolates whether nnet() itself reproduces across R/nnet versions.
# Book config verbatim otherwise: rang=0.1, maxit=200, set.seed(555).
lib <- Sys.getenv("EXTRA_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
library(nnet)
args <- commandArgs(trailingOnly = TRUE)
tag  <- if (length(args) >= 1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work")
setwd(file.path(work, "docker_sre"))

d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3", "bio7", "bio11", "bio12"); X <- d[, p]; y <- d$VulpesVulpes

set.seed(555)
nnet.Init  <- nnet(X, y, size = 2, rang = 0.1, decay = 5e-4,  maxit = 200, trace = FALSE)
set.seed(555)
nnet.Final <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = 200, trace = FALSE)

pred <- data.frame(init  = as.numeric(predict(nnet.Init,  X)),
                   final = as.numeric(predict(nnet.Final, X)))
write.csv(pred, paste0("out_ann_", tag, ".csv"), row.names = FALSE)

cat("=== ANN under:", R.version.string, "| nnet", as.character(packageVersion("nnet")),
    "( tag =", tag, ") ===\n")
cat("final pred range:", round(range(pred$final), 4),
    "| mean:", round(mean(pred$final), 4), "\n")
cat("wrote out_ann_", tag, ".csv\n", sep = "")
