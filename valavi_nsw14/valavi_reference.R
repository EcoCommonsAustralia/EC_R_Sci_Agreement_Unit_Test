# valavi_reference.R
# Reproduce Valavi et al. (2021) SDM reference models + evaluation for a single
# disdat species, using their EXACT configs. Produces ROC / PRC / correlation
# against the independent presence-absence evaluation data (disPa).
#
# Usage:  Rscript valavi_reference.R <region> <spid> <models,comma,sep>
#   e.g.  Rscript valavi_reference.R NSW nsw14 glm,gam,rf,mars,maxent,brt
# Output: valavi_reference_results.csv (appended)

options(stringsAsFactors = FALSE)
options(java.parameters = "-Xmx2g")
suppressPackageStartupMessages({
  library(disdat)
})
VALAVI_DIR <- file.path("Roozbeh_Valavi_2021", "DataS1")
source(file.path(VALAVI_DIR, "modelling_codes", "vars.R"))  # covars + myscope + myform

categoricalvars <- c("ontveg", "vegsys", "toxicats", "age", "calc")
covars_list <- list(AWT=awt_vars, CAN=can_vars, NSW=nsw_vars,
                    NZ=nz_vars, SA=sa_vars, SWI=swi_vars)
.valavi_env <- new.env()   # stash BRT best.trees

# --- faithful species counter n (matches Valavi's loop seed = sum(occ)+300+n) ---
region_order <- c("AWT", "CAN", "NSW", "NZ", "SA", "SWI")
species_index <- function(region, spid) {
  n <- 0
  for (r in region_order) {
    sp <- unique(disPo(r)$spid)
    if (r == region) return(n + which(sp == spid))
    n <- n + length(sp)
  }
  NA
}

# --- Valavi's exact data prep ---
prepare_data <- function(region, spid, normalize = TRUE, bg50k = TRUE) {
  covars <- covars_list[[region]]
  presences <- disPo(region)
  background <- if (bg50k)
    read.csv(file.path(VALAVI_DIR, "background_50k", paste0(region, ".csv"))) else
    disBg(region)
  sp_presence <- presences[presences$spid == spid, ]
  pr_bg <- rbind(sp_presence, background)
  grp <- if (region %in% c("AWT", "NSW")) sp_presence[, "group"][1] else NULL
  evaluation  <- if (is.null(grp)) disEnv(region) else disEnv(region, grp)
  testing_pa  <- if (is.null(grp)) disPa(region)  else disPa(region, grp)
  # categoricals -> factor, align eval levels with training
  for (v in intersect(names(pr_bg), categoricalvars)) {
    pr_bg[, v]      <- as.factor(pr_bg[, v])
    evaluation[, v] <- as.factor(evaluation[, v])
    evaluation[, v] <- forcats::fct_expand(evaluation[, v], levels(pr_bg[, v]))
    evaluation[, v] <- forcats::fct_relevel(evaluation[, v], levels(pr_bg[, v]))
  }
  model_data <- pr_bg[, c("occ", covars)]
  if (normalize) for (v in covars[!covars %in% categoricalvars]) {
    m <- mean(model_data[, v]); s <- sd(model_data[, v])
    model_data[, v] <- (model_data[, v] - m) / s
    evaluation[, v] <- (evaluation[, v] - m) / s
  }
  list(model_data = model_data, evaluation = evaluation,
       testing_pa = testing_pa, covars = covars, spid = spid, region = region)
}

# --- evaluation (Valavi's model_evaluation.R): precrec ROC + PRC, correlation ---
evaluate <- function(pred, d) {
  suppressPackageStartupMessages(library(precrec))
  y <- d$testing_pa[, d$spid]
  a <- precrec::auc(precrec::evalmod(scores = pred, labels = y))
  list(roc = a$aucs[a$curvetypes == "ROC"],
       prc = a$aucs[a$curvetypes == "PRC"],
       cor = cor(pred, y))
}

# ---------------- exact model configs ----------------
fit_glm <- function(d, seed) {
  suppressPackageStartupMessages(library(gam))
  md <- d$model_data
  prNum <- sum(md$occ == 1); bgNum <- sum(md$occ == 0)
  wt <- ifelse(md$occ == 1, 1, prNum / bgNum)
  set.seed(seed)
  lm1 <- glm(occ ~ ., data = md, weights = wt, family = binomial("logit"))
  mod <- gam::step.Gam(lm1, scope = myscope[[d$region]], direction = "both",
                       data = md, trace = FALSE)
  predict(mod, d$evaluation, type = "response")
}
fit_gam <- function(d, seed) {
  # Valavi's GAM.R config: mgcv::gam with region formula (myform), down-weighted
  # background, REML. Data are normalized (same as GLM/RF/MARS/BRT).
  suppressPackageStartupMessages(library(mgcv))
  md <- d$model_data
  prNum <- sum(md$occ == 1); bgNum <- sum(md$occ == 0)
  wt <- ifelse(md$occ == 1, 1, prNum / bgNum)
  form <- as.formula(myform[[d$region]])
  environment(form) <- environment()   # so gam() can find `wt`
  set.seed(seed)
  mod <- mgcv::gam(formula = form, data = md,
                   family = binomial(link = "logit"),
                   weights = wt, method = "REML")
  as.numeric(predict(mod, d$evaluation, type = "response"))
}
fit_rf <- function(d, seed) {
  suppressPackageStartupMessages(library(randomForest))
  md <- d$model_data; md$occ <- as.factor(md$occ)
  set.seed(seed)
  mod <- randomForest(occ ~ ., data = md, ntree = 500)
  as.numeric(predict(mod, d$evaluation, type = "prob")[, "1"])
}
fit_mars <- function(d, seed) {
  suppressPackageStartupMessages({library(earth); library(caret)})
  md <- d$model_data
  k <- ifelse(sum(md$occ) < 10, 2, 5)
  md$occ <- as.factor(md$occ); levels(md$occ) <- c("C0", "C1")
  set.seed(seed)
  mod <- caret::train(occ ~ ., data = md, method = "earth", metric = "ROC",
                      trControl = caret::trainControl(method = "cv", number = k,
                        classProbs = TRUE, summaryFunction = caret::twoClassSummary),
                      tuneGrid = expand.grid(nprune = 2:20, degree = 1), thresh = 1e-5)
  predict(mod, d$evaluation[, d$covars], type = "prob")[, "C1"]
}
fit_maxent <- function(d, seed) {
  suppressPackageStartupMessages(library(dismo))
  md <- d$model_data  # NOTE: Valavi does NOT normalize for MaxEnt
  set.seed(seed)
  mf <- file.path("Roozbeh_Valavi_2021", "maxent_files"); dir.create(mf, showWarnings = FALSE)
  mod <- dismo::maxent(x = md[, 2:ncol(md)], p = md$occ,
                       removeDuplicates = FALSE, path = mf, args = c("nothreshold"))
  as.numeric(predict(mod, d$evaluation, args = c("outputformat=cloglog")))
}
fit_brt <- function(d, seed) {
  # Valavi's BRT.R config, incl. the retry/back-off loop that lowers
  # learning.rate / n.trees / tree.complexity when gbm.step returns NULL.
  suppressPackageStartupMessages(library(dismo))
  md <- d$model_data
  prNum <- sum(md$occ == 1); bgNum <- sum(md$occ == 0)
  wt <- ifelse(md$occ == 1, 1, prNum / bgNum)
  set.seed(seed)
  mod <- NULL; ntrees <- 50; lrate <- 0.001
  tcomplexity <- ifelse(prNum < 50, 1, 5); m <- 0
  while (is.null(mod)) {
    m <- m + 1
    if (m < 11) { ntrees <- 50; lrate <- 0.001 }
    else if (m < 21) { lrate <- 0.0001 }
    else if (m < 31) { ntrees <- 25; lrate <- 0.0001 }
    else if (m < 41) { ntrees <- 25; lrate <- 0.0001; tcomplexity <- ifelse(prNum < 50, 1, 3) }
    else break
    try(mod <- dismo::gbm.step(data = md, gbm.x = 2:ncol(md), gbm.y = 1,
                               family = "bernoulli", site.weights = wt,
                               tree.complexity = tcomplexity, learning.rate = lrate,
                               bag.fraction = 0.75, n.trees = ntrees, n.folds = 5,
                               max.trees = 10000, silent = TRUE, plot.main = FALSE),
        silent = TRUE)
  }
  if (is.null(mod)) stop("gbm.step returned NULL after back-off retries")
  .valavi_env$best_trees <- mod$gbm.call$best.trees
  as.numeric(predict(mod, d$evaluation, n.trees = mod$gbm.call$best.trees, type = "response"))
}
FITTERS <- list(glm = fit_glm, gam = fit_gam, rf = fit_rf, mars = fit_mars,
                maxent = fit_maxent, brt = fit_brt)

# ---------------- driver ----------------
run_reference <- function(region, spid, models, normalize_default = TRUE, bg50k = TRUE) {
  n <- species_index(region, spid)
  rows <- list()
  for (m in models) {
    # MaxEnt is fit on un-normalized data per Valavi
    norm <- if (m %in% c("maxent")) FALSE else normalize_default
    d <- prepare_data(region, spid, normalize = norm, bg50k = bg50k)
    seed <- sum(d$model_data$occ) + 300 + n
    .valavi_env$best_trees <- NA
    t0 <- proc.time()
    pred <- tryCatch(FITTERS[[m]](d, seed), error = function(e) {
      message(sprintf("  [%s] FAILED: %s", m, conditionMessage(e))); NULL })
    if (is.null(pred)) next
    el <- (proc.time() - t0)[3]
    ev <- evaluate(pred, d)
    bt <- if (m == "brt") .valavi_env$best_trees else NA
    rows[[m]] <- data.frame(region = region, spid = spid, model = m,
                            roc = round(ev$roc, 5), prc = round(ev$prc, 5),
                            cor = round(ev$cor, 5), best_trees = bt,
                            seconds = round(el, 1), seed = seed)
    cat(sprintf("  %-7s ROC=%.4f  PRC=%.4f  cor=%.4f  (%.1fs)\n",
                m, ev$roc, ev$prc, ev$cor, el))
  }
  do.call(rbind, rows)
}

# ---- CLI ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2) {
  region <- args[1]; spid <- args[2]
  models <- if (length(args) >= 3) strsplit(args[3], ",")[[1]]
            else c("glm","gam","rf","mars","maxent","brt")
  bg50k <- !(length(args) >= 4 && args[4] %in% c("10k", "disbg"))
  cat(sprintf("Valavi reference | region=%s species=%s | bg=%s | models: %s\n",
              region, spid, ifelse(bg50k, "50k", "10k"), paste(models, collapse = ", ")))
  res <- run_reference(region, spid, models, bg50k = bg50k)
  out <- "valavi_reference_results.csv"
  write.table(res, out, sep = ",", row.names = FALSE,
              col.names = !file.exists(out), append = file.exists(out))
  cat("\nWritten to", out, "\n")
  print(res, row.names = FALSE)
}
