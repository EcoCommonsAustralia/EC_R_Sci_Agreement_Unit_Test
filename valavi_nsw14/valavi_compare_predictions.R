# Compare OUR reproduced predictions against Valavi's ACTUAL published
# per-species predictions (Roozbeh_Valavi_2021/Models_prediction/) for nsw14.
# Reports: our AUC vs their AUC, and cor(our_pred, their_pred) aligned by siteid.
suppressWarnings(source("valavi_reference.R"))   # functions only (no CLI args)
suppressPackageStartupMessages({library(disdat); library(precrec)})

REGION <- "NSW"; SPID <- "nsw14"
PDIR <- file.path("Roozbeh_Valavi_2021", "Models_prediction")
pa  <- disPa(REGION, group = "db")
lab <- setNames(pa[[SPID]], pa$siteid)

their_files <- c(glm = "GLM/nsw14_glm.csv",
                 rf = "RF/nsw14_rf.csv",
                 mars = "MARS unweighted/nsw14_mars_unweighted.csv",
                 maxnet = "MaxNet/nsw14_maxnet.csv",
                 maxent = "MaxEnt/nsw14_maxent.csv",
                 brt = "BRT/nsw14_brt.csv")

auc_of <- function(scores, siteids) {
  y <- lab[as.character(siteids)]
  ok <- !is.na(scores) & !is.na(y)
  a <- precrec::auc(precrec::evalmod(scores = scores[ok], labels = y[ok]))
  c(roc = a$aucs[a$curvetypes == "ROC"], prc = a$aucs[a$curvetypes == "PRC"])
}

n <- species_index(REGION, SPID)
out <- list()
for (m in names(their_files)) {
  their <- read.csv(file.path(PDIR, their_files[m]))
  their_auc <- auc_of(their$prediction, their$siteid)
  norm <- !(m %in% c("maxent", "maxnet"))
  bg50 <- if (m == "brt") FALSE else TRUE          # brt on 10k (50k needs ~1h)
  d <- prepare_data(REGION, SPID, normalize = norm, bg50k = bg50)
  seed <- sum(d$model_data$occ) + 300 + n
  pred <- FITTERS[[m]](d, seed)
  siteids <- as.character(d$evaluation$siteid)
  our_auc <- auc_of(pred, siteids)
  their_v <- setNames(their$prediction, their$siteid)
  our_v   <- setNames(pred, siteids)
  common  <- intersect(siteids, names(their_v))
  pred_cor <- cor(our_v[common], their_v[common], use = "complete.obs")
  out[[m]] <- data.frame(model = m,
                         our_roc = round(our_auc["roc"], 4), their_roc = round(their_auc["roc"], 4),
                         our_prc = round(our_auc["prc"], 4), their_prc = round(their_auc["prc"], 4),
                         pred_cor = round(pred_cor, 4),
                         bg = ifelse(bg50, "50k", "10k"))
  cat(sprintf("%-7s our_ROC=%.4f their_ROC=%.4f | our_PRC=%.4f their_PRC=%.4f | pred_cor=%.4f\n",
              m, our_auc["roc"], their_auc["roc"], our_auc["prc"], their_auc["prc"], pred_cor))
}
res <- do.call(rbind, out)
write.csv(res, "valavi_match_comparison.csv", row.names = FALSE)
cat("\nWritten to valavi_match_comparison.csv\n"); print(res, row.names = FALSE)
