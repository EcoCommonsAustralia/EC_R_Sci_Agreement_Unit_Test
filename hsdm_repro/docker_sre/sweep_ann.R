# Does letting nnet converge remove the cross-version divergence?
# Fit from the identical seed at increasing maxit; save loss + predictions.
library(nnet)
args <- commandArgs(trailingOnly = TRUE); tag <- if (length(args)>=1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work"); setwd(file.path(work, "docker_sre"))
d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3","bio7","bio11","bio12"); X <- d[, p]; y <- d$VulpesVulpes

maxits <- c(50, 200, 1000, 3000, 8000)
res <- lapply(maxits, function(m) {
  set.seed(555)
  nn <- nnet(X, y, size = 6, rang = 0.1, decay = 0.001, maxit = m, trace = FALSE)
  list(maxit = m, conv = nn$convergence, val = nn$value, pred = as.numeric(predict(nn, X)))
})
names(res) <- paste0("m", maxits)
saveRDS(res, paste0("sweep_ann_", tag, ".rds"))
for (r in res) cat(sprintf("maxit=%-5d converged=%d  loss=%.3f\n", r$maxit, 1-r$conv, r$val))
