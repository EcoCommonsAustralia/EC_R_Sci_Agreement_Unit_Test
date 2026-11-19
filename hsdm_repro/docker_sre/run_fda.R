# Run the book's FDA (§11.3) under a given R version and save predictions.
# fda(VulpesVulpes ~ 1+bio3+bio7+bio11+bio12, method=mars) — deterministic (MARS).
lib <- Sys.getenv("EXTRA_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
library(mda)
args <- commandArgs(trailingOnly = TRUE)
tag  <- if (length(args) >= 1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work")
setwd(file.path(work, "docker_sre"))

d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3", "bio7", "bio11", "bio12")

fda_mod <- fda(VulpesVulpes ~ 1 + bio3 + bio7 + bio11 + bio12, data = d, method = mars)
pred <- data.frame(fda = predict(fda_mod, d[, p], type = "posterior")[, 2])
write.csv(pred, paste0("out_fda_", tag, ".csv"), row.names = FALSE)

cat("=== FDA under:", R.version.string, "| mda", as.character(packageVersion("mda")),
    "( tag =", tag, ") ===\n")
cat("pred range:", round(range(pred$fda), 4), "| mean:", round(mean(pred$fda), 4), "\n")
cat("wrote out_fda_", tag, ".csv\n", sep = "")
