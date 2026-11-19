# Continuous raster prediction maps for Valavi's nsw14 models — faithful config.
# Env params:
#   AGG    aggregation factor (1 = full resolution; default 1)
#   BG     background: "50k" (Valavi study) or "10k" (disBg demo); default "50k"
#   MODELS comma list of GLM,GAM,MaxEnt,MARS,RF,BRT (default all)
#   SUF    output filename suffix (default "_fullres_50k")
# Uses NSW OSF grids in Roozbeh_Valavi_2021/env_grids/nsw/.
options(java.parameters = "-Xmx6g")   # must precede rJava/dismo::maxent
suppressPackageStartupMessages({
  library(disdat); library(terra); library(sf)
  library(gam); library(mgcv); library(randomForest); library(earth); library(caret)
  library(dismo)
})
source(file.path("Roozbeh_Valavi_2021", "DataS1", "modelling_codes", "vars.R"))

REGION <- "NSW"; SPID <- "nsw14"
covars <- c("cti","disturb","mi","rainann","raindq","rugged","soildepth",
            "soilfert","solrad","tempann","topo","vegsys")
cont   <- setdiff(covars, "vegsys")
AGG <- as.integer(Sys.getenv("AGG", "1"))
BG  <- Sys.getenv("BG", "50k")
SUF <- Sys.getenv("SUF", "_fullres_50k")
MODELS <- strsplit(Sys.getenv("MODELS", "GLM,GAM,MaxEnt,MARS,RF,BRT"), ",")[[1]]

## Valavi per-species seed: sum(occ) + 300 + n, n = running species index
region_order <- c("AWT","CAN","NSW","NZ","SA","SWI")
species_index <- function(region, spid) {
  n <- 0; for (r in region_order) { sp <- unique(disPo(r)$spid)
    if (r == region) return(n + which(sp == spid)); n <- n + length(sp) }; NA }

## ---- raster stack ----
g <- "Roozbeh_Valavi_2021/env_grids/nsw"
ras <- rast(file.path(g, paste0(covars, ".tif"))); names(ras) <- covars
if (AGG > 1) {
  ras4 <- c(aggregate(ras[[cont]], fact = AGG, fun = "mean", na.rm = TRUE),
            aggregate(ras[["vegsys"]], fact = AGG, fun = "modal", na.rm = TRUE))
  names(ras4) <- c(cont, "vegsys")
} else ras4 <- ras
cat("grid:", paste(dim(ras4), collapse="x"), "| AGG =", AGG, "| BG =", BG, "\n")

## ---- training data (Valavi config) ----
pr <- disPo(REGION); pr <- pr[pr$spid == SPID, ]
bg <- if (BG == "50k") read.csv(file.path("Roozbeh_Valavi_2021","DataS1","background_50k","NSW.csv")) else disBg(REGION)
train <- rbind(pr, bg)[, c("occ", covars)]
train$vegsys <- as.factor(train$vegsys)
mu  <- sapply(cont, function(v) mean(train[[v]])); sdv <- sapply(cont, function(v) sd(train[[v]]))
train_n <- train; for (v in cont) train_n[[v]] <- (train[[v]] - mu[v]) / sdv[v]
prNum <- sum(train$occ == 1); bgNum <- sum(train$occ == 0)
wt <- ifelse(train$occ == 1, 1, prNum / bgNum)
seed <- sum(train$occ) + 300 + species_index(REGION, SPID)
cat("seed:", seed, "| presences:", prNum, "| background:", bgNum, "\n")

## ---- raster cells -> data.frame (raw + normalised) ----
df <- as.data.frame(ras4, cells = TRUE, na.rm = TRUE)
df$vegsys <- factor(round(df$vegsys), levels = levels(train$vegsys))
df <- df[!is.na(df$vegsys), ]
df_raw <- df; df_n <- df; for (v in cont) df_n[[v]] <- (df[[v]] - mu[v]) / sdv[v]
tmpl <- ras4[[1]]; tmpl[] <- NA
cat("prediction cells:", nrow(df), "\n")

# chunked prediction -> raster (avoids Java/R OOM on ~9M cells); writes per-model tif
chunk_to_rast <- function(name, predfun, d, chunk = 5e5) {
  n <- nrow(d); res <- numeric(n); i <- 1
  while (i <= n) { j <- min(i + chunk - 1, n)
    res[i:j] <- predfun(d[i:j, , drop = FALSE]); i <- j + 1 }
  r <- tmpl; r[d$cell] <- res; names(r) <- name
  writeRaster(r, sprintf("valavi_nsw14_band_%s%s.tif", name, SUF), overwrite = TRUE)
  cat(name, "done\n"); r
}

maps <- list()
if ("GLM" %in% MODELS) { set.seed(seed)
  lm1 <- glm(occ ~ ., data = train_n, weights = wt, family = binomial("logit"))
  m <- gam::step.Gam(lm1, scope = nsw_scope, direction = "both", data = train_n, trace = FALSE)
  maps$GLM <- chunk_to_rast("GLM", function(x) predict(m, x, type = "response"), df_n) }
if ("GAM" %in% MODELS) {
  # mgcv::gam per Valavi GAM.R (myform, down-weighted, REML). fenv carries `wt`
  # and forces s() -> mgcv::s (gam pkg is also attached for GLM's step.Gam).
  fenv <- new.env(parent = environment())
  assign("wt", wt, envir = fenv); assign("s", mgcv::s, envir = fenv)
  form <- as.formula(myform[["NSW"]]); environment(form) <- fenv
  set.seed(seed)
  m <- mgcv::gam(formula = form, data = train_n, family = binomial("logit"),
                 weights = wt, method = "REML")
  maps$GAM <- chunk_to_rast("GAM", function(x) as.numeric(mgcv::predict.gam(m, x, type="response")), df_n) }
if ("RF" %in% MODELS) { set.seed(seed)
  tr <- train_n; tr$occ <- as.factor(tr$occ)
  m <- randomForest(occ ~ ., data = tr, ntree = 500)
  maps$RF <- chunk_to_rast("RF", function(x) as.numeric(predict(m, x, type="prob")[,"1"]), df_n) }
if ("MARS" %in% MODELS) { set.seed(seed)
  tm <- train_n; tm$occ <- as.factor(tm$occ); levels(tm$occ) <- c("C0","C1")
  m <- train(occ ~ ., data = tm, method = "earth", metric = "ROC",
             trControl = trainControl(method="cv", number=5, classProbs=TRUE, summaryFunction=twoClassSummary),
             tuneGrid = expand.grid(nprune=2:20, degree=1), thresh=1e-5)
  maps$MARS <- chunk_to_rast("MARS", function(x) predict(m, x[,covars], type="prob")[,"C1"], df_n) }
if ("MaxEnt" %in% MODELS) { set.seed(seed)
  mf <- file.path("Roozbeh_Valavi_2021","maxent_files"); dir.create(mf, showWarnings=FALSE)
  m <- dismo::maxent(x = train[, covars], p = train$occ, removeDuplicates = FALSE, path = mf, args = "nothreshold")
  maps$MaxEnt <- chunk_to_rast("MaxEnt", function(x) as.numeric(predict(m, x, args="outputformat=cloglog")), df_raw) }
if ("BRT" %in% MODELS) { set.seed(seed)
  mbrt <- NULL; ntrees <- 50; lrate <- 0.001; tc <- ifelse(prNum<50,1,5); k <- 0
  while (is.null(mbrt) && k < 41) { k <- k+1
    if (k<11){ntrees<-50;lrate<-0.001} else if(k<21){lrate<-1e-4} else if(k<31){ntrees<-25;lrate<-1e-4} else {ntrees<-25;lrate<-1e-4;tc<-ifelse(prNum<50,1,3)}
    try(mbrt <- dismo::gbm.step(data=train_n, gbm.x=2:ncol(train_n), gbm.y=1, family="bernoulli",
        site.weights=wt, tree.complexity=tc, learning.rate=lrate, bag.fraction=0.75,
        n.trees=ntrees, n.folds=5, max.trees=10000, silent=TRUE, plot.main=FALSE), silent=TRUE) }
  bt <- mbrt$gbm.call$best.trees
  maps$BRT <- chunk_to_rast("BRT", function(x) as.numeric(predict(mbrt, x, n.trees=bt, type="response")), df_n)
  cat("BRT best.trees =", bt, "\n") }

out <- rast(maps); names(out) <- names(maps)
writeRaster(out, paste0("valavi_nsw14_continuous", SUF, ".tif"), overwrite = TRUE)
cat("wrote valavi_nsw14_continuous", SUF, ".tif with bands:", paste(names(out), collapse=","), "\n", sep="")
