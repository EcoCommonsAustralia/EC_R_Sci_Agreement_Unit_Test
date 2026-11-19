# Regenerate the "EcoCommons vs benchmark — every test" scatter, GROUPED BY
# ALGORITHM (matching the overview table). Runs all 11 agreement pipelines in the
# ecocommons package, pairs each EcoCommons projection with its benchmark raster,
# and plots benchmark (x) vs EcoCommons (y) per panel with the 1:1 line + Pearson r.
#
# Layout (facet_wrap ncol = 2, one algorithm per row):
#   GLM     [Bradypus] [nsw14]      GAM     [nsw14]
#   MaxEnt  [Bradypus] [nsw14]      RF      [Bradypus] [nsw14]
#   BRT     [Anguilla] [nsw14]      MARS    [nsw14]
#   Bioclim [Bradypus]
#
# NOTE: run locally the EcoCommons side is subject to the version-drift caveats
# documented in the notebook (esp. BRT / gbm); r is computed on raw values and is
# scale-invariant, axes are per-panel min-max scaled only so heterogeneous output
# scales (biomod2 0-1000 vs dismo 0-1) are visually comparable on one 1:1 line.
#
#   Rscript regenerate_ec_vs_benchmark.R
suppressWarnings({
  Sys.setenv(JAVA_OPTS = "-Xmx2g"); options(java.parameters = "-Xmx2g")
})
PKG <- "/Users/xiangzhaoqcif/dev/ecocommons_debug"
OUT <- "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/ec_vs_benchmarks_all.png"
setwd(PKG)
suppressMessages(devtools::load_all(PKG, quiet = TRUE))
source(file.path(PKG, "tests/testthat/helper-sdm_agreement.R"))
suppressMessages({library(terra); library(ggplot2); library(dplyr)})

base_dir <- here::here("tests", "testthat", "input_files", "sdm_projection_agreement")

## paired (benchmark, EC) non-NA values for one panel
pair_vals <- function(bench_path, proj_path) {
  b <- rast(bench_path); p <- rast(proj_path)
  if (!isTRUE(try(compareGeom(b, p, stopOnError = FALSE), silent = TRUE)))
    p <- resample(p, b, method = "near")
  v <- data.frame(bench = values(b)[, 1], ec = values(p)[, 1])
  v[is.finite(v$bench) & is.finite(v$ec), ]
}

## run one single-species test (mirrors test-sdm_projection_agreement.R)
run_single <- function(spec) {
  src <- EC_read_json(file.path(base_dir, spec$json))
  jf  <- spec$reset(src)
  EC.params <- jf$params; EC.env <- jf$env
  if (isTRUE(spec$rtp0)) EC.params$randomtestpoints <- 0
  EC_set_seed(EC.params$random_seed)
  clean_outputs()
  response   <- EC_build_response(EC.params)
  predictor  <- EC_build_predictor(EC.params)
  constraint <- EC_build_constraint(EC.params)
  dataset    <- EC_build_dataset(EC.env, predictor, constraint, response)
  modeller   <- match.fun(spec$modeller)
  if (isTRUE(spec$uses_mc)) {
    mc <- EC_format_biomod2(EC.env, true.absen = dataset$absen,
      pseudo.absen.points = dataset$pa_number_point, pseudo.absen.strategy = "random",
      pseudo.absen.disk.min = EC.params$pa_disk_min, pseudo.absen.disk.max = EC.params$pa_disk_max,
      pseudo.absen.sre.quant = EC.params$pa_sre_quant, climate.data = dataset$current_climate,
      occur = dataset$occur, species.name = response$occur_species,
      save.pseudo.absen = TRUE, save.env.absen = TRUE, save.env.occur = TRUE,
      generate.background.data = FALSE)
    suppressWarnings(modeller(EC.params, EC.env, response, predictor, constraint, dataset, mc))
  } else {
    suppressWarnings(modeller(EC.params, EC.env, response, predictor, constraint, dataset))
  }
  proj <- list.files(file.path(EC.env$outputdir, "eval"),
                     pattern = spec$pattern, full.names = TRUE)
  stopifnot(length(proj) == 1)
  v <- pair_vals(spec$benchmark, proj[1]); clean_outputs(); v
}

single_specs <- list(
  glm = list(json = "glm_sci_agreement.json", reset = reset_json_paths_glm_agreement,
    uses_mc = TRUE, modeller = "EC_modelling_glm", pattern = "^Proj_current.+GLM\\.tif$",
    benchmark = file.path(base_dir, "bradypus_variegatus_glm_biomod2.tif"),
    panel = "GLM · Bradypus"),
  maxent = list(json = "maxent_sci_agreement.json", reset = reset_json_paths_maxent_agreement,
    uses_mc = FALSE, rtp0 = TRUE, modeller = "EC_modelling_maxent",
    pattern = "^Proj_current_.*maxent_cloglog\\.tif$",
    benchmark = file.path(base_dir, "maxent_sci_agreement_bradypus_variegatus_avg.tif"),
    panel = "MaxEnt · Bradypus"),
  rf = list(json = "rf_sci_agreement.json", reset = reset_json_paths_rf_agreement,
    uses_mc = TRUE, modeller = "EC_modelling_rf", pattern = "^Proj_current.+RF\\.tif$",
    benchmark = file.path(base_dir, "bradypus_variegatus_rf_biomod2.tif"),
    panel = "RF · Bradypus"),
  brt = list(json = "brt_sci_agreement.json", reset = reset_json_paths_brt_agreement,
    uses_mc = TRUE, modeller = "EC_modelling_brt", pattern = "^Proj_current_.+_BRT\\.tif$",
    benchmark = file.path(base_dir, "anguilla_sci_agreement_input",
                          "anguilla_australis_brt_benchmark.tif"),
    panel = "BRT · Anguilla"),
  bioclim = list(json = "bioclim_sci_agreement.json", reset = reset_json_paths_bioclim_agreement,
    uses_mc = TRUE, modeller = "EC_modelling_bioclim", pattern = "^Proj_current.+bioclim\\.tif$",
    benchmark = file.path(base_dir, "bradypus_variegatus_bioclim.tif"),
    panel = "Bioclim · Bradypus")
)

panels <- list()
for (nm in names(single_specs)) {
  s <- single_specs[[nm]]
  cat("== single:", nm, "==\n")
  v <- tryCatch(run_single(s),
                error = function(e) { message("FAIL single ", nm, ": ", conditionMessage(e)); NULL })
  if (!is.null(v) && nrow(v) > 0) { v$panel <- s$panel; panels[[s$panel]] <- v }
}

nsw_panel <- c(glm = "GLM · nsw14", gam = "GAM · nsw14", maxent = "MaxEnt · nsw14",
               rf = "RF · nsw14", mars = "MARS · nsw14", brt = "BRT · nsw14")
for (nm in names(nsw14_specs)) {
  cat("== nsw14:", nm, "==\n")
  v <- tryCatch({
    res <- run_nsw14_agreement(nsw14_specs[[nm]])
    pv <- pair_vals(res$benchmark, res$projection); clean_outputs(); pv
  }, error = function(e) { message("FAIL nsw14 ", nm, ": ", conditionMessage(e)); NULL })
  if (!is.null(v) && nrow(v) > 0) { v$panel <- nsw_panel[[nm]]; panels[[nsw_panel[[nm]]]] <- v }
}

df <- do.call(rbind, panels)
saveRDS(df, "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/ec_vs_benchmark_pairs.rds")

## per-panel Pearson r (scale-invariant, on raw values)
rlab <- df %>% group_by(panel) %>% summarise(r = cor(bench, ec, use = "complete.obs"), .groups = "drop")
## per-panel min-max scaling of both axes so heterogeneous scales share one 1:1 frame
norm01 <- function(x) { rg <- range(x, na.rm = TRUE); if (diff(rg) == 0) rep(0.5, length(x)) else (x - rg[1]) / diff(rg) }
dfn <- df %>% group_by(panel) %>% mutate(bx = norm01(bench), ey = norm01(ec)) %>% ungroup()
set.seed(1)
dfp <- dfn %>% group_by(panel) %>% slice_sample(n = 3000) %>% ungroup()

lev <- c("GLM · Bradypus", "GLM · nsw14", "GAM · nsw14", "MaxEnt · Bradypus", "MaxEnt · nsw14",
         "RF · Bradypus", "RF · nsw14", "BRT · Anguilla", "BRT · nsw14",
         "MARS · nsw14", "Bioclim · Bradypus")
lev <- lev[lev %in% unique(df$panel)]
dfp$panel  <- factor(dfp$panel,  levels = lev)
rlab$panel <- factor(rlab$panel, levels = lev)
rlab$lab   <- sprintf("r = %.3f", rlab$r)

p <- ggplot(dfp, aes(bx, ey)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(shape = 21, size = 0.9, stroke = 0.1, fill = "#2c7fb8", colour = "grey30", alpha = 0.45) +
  geom_text(data = rlab, aes(0.03, 0.97, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 3, fontface = "bold") +
  facet_wrap(~ panel, ncol = 2) +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(title = "EcoCommons vs benchmark — every test (grouped by algorithm)",
       subtitle = "Benchmark (x) vs EcoCommons projection (y); per-panel min–max scaled, dashed = 1:1. r = Pearson on raw values.",
       x = "Benchmark", y = "EcoCommons") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "#eef5fb"),
        strip.text = element_text(face = "bold"),
        panel.grid = element_line(colour = "grey93"))

ggsave(OUT, p, width = 7.5, height = 15, dpi = 150)
cat("wrote", OUT, "\n")
print(as.data.frame(rlab[, c("panel", "lab")]), row.names = FALSE)
