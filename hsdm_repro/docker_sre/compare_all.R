# Summarise cross-R-version agreement for SRE, ANN, GBM.
setwd("/Users/xiangzhaoqcif/dev/hsdm/hsdm/docker_sre")
n <- nrow(read.csv("out_pred_R341.csv"))

## SRE — binary (use the 97.5% envelope, q0.025)
s1 <- read.csv("out_pred_R341.csv")$q0.025
s2 <- read.csv("out_pred_R450host.csv")$q0.025
cat("SRE  (binary, 97.5%): cells differing =", sum(s1 != s2), "/", n,
    "| agreement =", round(100*mean(s1==s2),4), "%\n")

## ANN — continuous (final model)
a1 <- read.csv("out_ann_R341.csv")$final
a2 <- read.csv("out_ann_R450host.csv")$final
cat("ANN  (final): Pearson r =", round(cor(a1,a2),4),
    "| max|diff| =", round(max(abs(a1-a2)),4),
    "| mean|diff| =", round(mean(abs(a1-a2)),4), "\n")

## GBM — continuous
g1 <- read.csv("out_gbm_R341.csv")$gbm
g2 <- read.csv("out_gbm_R450host.csv")$gbm
cat("GBM  : Pearson r =", round(cor(g1,g2),4),
    "| max|diff| =", round(max(abs(g1-g2)),4),
    "| mean|diff| =", round(mean(abs(g1-g2)),4), "\n")
