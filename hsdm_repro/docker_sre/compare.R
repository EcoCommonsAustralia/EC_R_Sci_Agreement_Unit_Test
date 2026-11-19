# Compare SRE outputs: R 3.4.1 vs R 4.5.0 (same old code), and vs biomod2 4.2.2 bm_SRE.
suppressPackageStartupMessages(library(biomod2))
setwd("/Users/xiangzhaoqcif/dev/hsdm/hsdm/docker_sre")

old341 <- read.csv("out_pred_R341.csv")      # old sre() under R 3.4.1
old450 <- read.csv("out_pred_R450host.csv")  # old sre() under R 4.5.0

cat("================ 1) R 3.4.1  vs  R 4.5.0  (identical old sre() code) ================\n")
for (q in colnames(old341)) {
  ndiff <- sum(old341[[q]] != old450[[q]])
  cat(sprintf("  %-7s : %d of %d cells differ  ->  %s\n",
              q, ndiff, nrow(old341), if (ndiff == 0) "IDENTICAL" else "DIFF"))
}

b341 <- read.csv("out_bounds_R341.csv", row.names = 1)
b450 <- read.csv("out_bounds_R450host.csv", row.names = 1)
cat("\n  max abs difference in quantile bounds (extrem.cond, q=0.025):",
    max(abs(as.matrix(b341) - as.matrix(b450))), "\n")

cat("\n================ 2) old sre() (3.3-7)  vs  biomod2 4.2.2 bm_SRE ================\n")
d <- read.csv("/Users/xiangzhaoqcif/dev/hsdm/hsdm/data/tabular/species/mammals_and_bioclim_table.csv", row.names = 1)
p <- c("bio3","bio7","bio11","bio12"); X <- d[,p]; y <- d$VulpesVulpes
for (q in c(0, 0.025, 0.05)) {
  new_bm <- as.numeric(bm_SRE(resp.var = y, expl.var = X, new.env = X, quant = q))
  col <- c("q0","q0.025","q0.05")[match(q, c(0,0.025,0.05))]
  ndiff <- sum(old341[[col]] != new_bm)
  cat(sprintf("  quant=%-5s : %d of %d cells differ  ->  %s\n",
              q, ndiff, length(y), if (ndiff == 0) "IDENTICAL" else "DIFF"))
}
