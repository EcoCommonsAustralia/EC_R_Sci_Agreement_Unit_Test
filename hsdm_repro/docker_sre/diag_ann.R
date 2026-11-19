# Diagnose WHY ANN diverges across R versions despite identical config.
# Split the pipeline: (1) initial random weights (RNG), (2) convergence at maxit=200.
library(nnet)
args <- commandArgs(trailingOnly = TRUE); tag <- if (length(args)>=1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work"); setwd(file.path(work, "docker_sre"))
d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3","bio7","bio11","bio12"); X <- d[, p]; y <- d$VulpesVulpes

## (1) initial weights only (maxit = 0 → no training, just the runif init)
set.seed(555)
m0 <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = 0, trace = FALSE)

## (2) full fit
set.seed(555)
mF <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = 200, trace = FALSE)

## (3) also: does the SAME fixed starting weights converge to the same place?
##     (removes RNG from the equation entirely)
fixedWts <- rep(0.1, length(mF$wts))
mFix <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = 200,
             Wts = fixedWts, trace = FALSE)

cat("=== tag", tag, "|", R.version.string, "| nnet", as.character(packageVersion("nnet")), "===\n")
cat("nwts:", length(mF$wts), "\n")
cat("init wts[1:6]      :", round(m0$wts[1:6], 6), "\n")
cat("converged (0=yes,1=hit maxit):", mF$convergence, "\n")
cat("final loss value   :", round(mF$value, 6), "\n")
cat("fixed-start loss    :", round(mFix$value, 6), "| converged:", mFix$convergence, "\n")
saveRDS(list(init = m0$wts, final = mF$wts, conv = mF$convergence, val = mF$value,
             fix_final = mFix$wts, fix_val = mFix$value, fix_conv = mFix$convergence,
             pred_free = as.numeric(predict(mF, X)),
             pred_fix  = as.numeric(predict(mFix, X))),
        paste0("diag_ann_", tag, ".rds"))
