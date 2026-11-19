# Run the VERBATIM biomod2 3.3-7 sre() on the book's data, at the book's 3 quantiles.
# Shared script: runs identically under R 3.4.1 (container) and current R.
# Usage: Rscript run_sre.R <output_tag>
args <- commandArgs(trailingOnly = TRUE)
tag  <- if (length(args) >= 1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work")   # /work in container, host path when set
setwd(file.path(work, "docker_sre"))

source("sre_biomod2_3.3-7.R")   # defines sre(), .check.params.sre(), .sre.projection()

d <- read.csv(file.path(work, "data/tabular/species/mammals_and_bioclim_table.csv"), row.names = 1)
p <- c("bio3", "bio7", "bio11", "bio12")

run_q <- function(q) {
  as.numeric(sre(Response    = d$VulpesVulpes,
                 Explanatory = d[, p],
                 NewData     = d[, p],
                 Quant       = q))
}

pred <- data.frame(
  q0     = run_q(0),      # 100% envelope (book pred_BIOCLIM)
  q0.025 = run_q(0.025),  # 97.5%        (book pred_BIOCLIM_025)
  q0.05  = run_q(0.05)    # 95%          (book pred_BIOCLIM_05)
)

# also capture the raw quantile bounds (extrem.cond) for q=0.025 to compare numerics
bounds <- sre(Response = d$VulpesVulpes, Explanatory = d[, p], NewData = d[, p],
              Quant = 0.025, return_extremcond = TRUE)

out_pred   <- paste0("out_pred_",   tag, ".csv")
out_bounds <- paste0("out_bounds_", tag, ".csv")
write.csv(pred,   out_pred,   row.names = FALSE)
write.csv(bounds, out_bounds, row.names = TRUE)

cat("=== SRE run under:", R.version.string, "( tag =", tag, ") ===\n")
cat("predicted presences  q0 / q0.025 / q0.05 :",
    sum(pred$q0), "/", sum(pred$q0.025), "/", sum(pred$q0.05), "\n")
cat("wrote", out_pred, "and", out_bounds, "\n")
