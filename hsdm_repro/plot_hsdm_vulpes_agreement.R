# NOTE: run this from the ecocommons_debug package root (it does pkgload::load_all(".")
# and reads test fixtures via here::here("tests","testthat",...)). Regenerates two
# notebook figures in hsdm_repro/. Kept here as provenance.
#   ec_hsdm_vulpes_agreement.png     — SRE / FDA / ANN / GBM (the first four)
#   ec_hsdm_vulpes_deterministic.png — GLM / GAM / MARS / CTA (deterministic batch)
#
# Each figure has a row per algorithm | our reproduction map | EcoCommons map
#   (shared 0-1 scale) | agreement scatter (reproduction x vs EcoCommons y, 1:1
#   line, Pearson r).
suppressMessages({
  library(pkgload); pkgload::load_all(".", quiet = TRUE)
  library(terra); library(ggplot2); library(patchwork)
})
source(here::here("tests", "testthat", "helper-sdm_agreement.R"))

# write figures into this repo (hsdm_repro/) regardless of cwd
figdir <- "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/hsdm_repro"

algos <- c("sre", "fda", "ann", "gbm")
rows <- list()
for (nm in algos) {
  message("running ", nm, " ...")
  res <- if (nm == "ann")   # ANN uses the 50x ensemble runner (changed from the book)
    suppressWarnings(suppressMessages(run_hsdm_ann_ensemble_agreement(hsdm_specs[[nm]])))
  else
    suppressWarnings(suppressMessages(run_hsdm_agreement(hsdm_specs[[nm]])))
  b <- terra::rast(res$benchmark); e <- terra::rast(res$projection)
  e <- terra::resample(e, b, method = "near")
  df <- as.data.frame(b, xy = TRUE, na.rm = FALSE); names(df)[3] <- "bench"
  df$ec <- terra::values(e)[, 1]
  df <- df[stats::complete.cases(df), ]
  rows[[nm]] <- list(df = df, pearson = res$pearson, spearman = res$spearman,
                     binary = (nm == "sre"))
}
clean_outputs(); setwd(here::here())

mapp <- function(df, col, title, binary) {
  g <- if (binary)
    ggplot(df, aes(x, y, fill = factor(round(get(col))))) + geom_raster() +
      scale_fill_manual(values = c(`0` = "grey85", `1` = "#1b7837"),
                        labels = c("absence", "presence"), name = NULL, drop = FALSE)
  else
    ggplot(df, aes(x, y, fill = get(col))) + geom_raster() +
      scale_fill_viridis_c(name = "suitability", limits = c(0, 1))
  g + coord_quickmap(expand = FALSE) + labs(title = title) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(size = 10, hjust = 0.5),
          legend.key.width = unit(7, "pt"))
}
scat <- function(df, pr, binary) {
  ggplot(df, aes(bench, ec)) +
    geom_abline(linetype = 2, colour = "grey55") +
    { if (binary) geom_jitter(width = 0.03, height = 0.03, size = 0.15, alpha = 0.15, colour = "#2c7fb8")
      else geom_point(size = 0.2, alpha = 0.15, colour = "#2c7fb8") } +
    annotate("text", -Inf, Inf, hjust = -0.1, vjust = 1.5, fontface = 2, size = 3.4,
             label = sprintf("Pearson r = %.3f", pr)) +
    coord_equal() + labs(x = "our HSDM reproduction", y = "EcoCommons") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank())
}
strip <- function(txt) ggplot() +
  annotate("text", 0, 0, label = txt, fontface = 2, size = 4.4) +
  theme_void() + theme(plot.background = element_rect(fill = "grey92", colour = NA))

titles <- c(sre = "SRE (envelope) — binary", fda = "FDA (MARS)",
            ann = "ANN — 50x ensemble (changed from book)", gbm = "GBM")
blocks <- lapply(algos, function(nm) {
  r <- rows[[nm]]
  strip(titles[[nm]]) /
    (mapp(r$df, "bench", "our HSDM reproduction", r$binary) |
     mapp(r$df, "ec", "EcoCommons", r$binary) |
     scat(r$df, r$pearson, r$binary)) +
    plot_layout(heights = c(0.12, 1))
})
fig <- wrap_plots(blocks, ncol = 1) +
  plot_annotation(
    title = "EcoCommons reproduces our HSDM Vulpes vulpes projections (SRE · FDA · ANN · GBM)",
    subtitle = "Benchmark = our verbatim reproduction of Guisan, Thuiller & Zimmermann (2017). Maps: predicted suitability; scatter: reproduction (x) vs EcoCommons (y), 1:1 line, Pearson r.",
    theme = theme(plot.title = element_text(face = "bold", size = 13),
                  plot.subtitle = element_text(size = 8.5)))

ggsave(file.path(figdir, "ec_hsdm_vulpes_agreement.png"), fig,
       width = 12, height = 11, dpi = 140, bg = "white")
cat("wrote ec_hsdm_vulpes_agreement.png\n")

## ---- deterministic batch figure (GLM / GAM / MARS / CTA) --------------------
# All four are deterministic learners that reproduce the book exactly. Same layout
# as above; all continuous (no binary special-case), all via run_hsdm_agreement().
det_algos <- c("glm", "gam", "mars", "cta")
det_rows <- list()
for (nm in det_algos) {
  message("running ", nm, " ...")
  res <- suppressWarnings(suppressMessages(run_hsdm_agreement(hsdm_specs[[nm]])))
  b <- terra::rast(res$benchmark); e <- terra::rast(res$projection)
  e <- terra::resample(e, b, method = "near")
  df <- as.data.frame(b, xy = TRUE, na.rm = FALSE); names(df)[3] <- "bench"
  df$ec <- terra::values(e)[, 1]
  df <- df[stats::complete.cases(df), ]
  det_rows[[nm]] <- list(df = df, pearson = res$pearson, spearman = res$spearman,
                         binary = FALSE)
}
clean_outputs(); setwd(here::here())

det_titles <- c(glm = "GLM (linear, logit)", gam = "GAM (default s())",
                mars = "MARS (earth, degree 1 — Mars_int1)", cta = "CTA (rpart, xval=10)")
det_blocks <- lapply(det_algos, function(nm) {
  r <- det_rows[[nm]]
  strip(det_titles[[nm]]) /
    (mapp(r$df, "bench", "our HSDM reproduction", r$binary) |
     mapp(r$df, "ec", "EcoCommons", r$binary) |
     scat(r$df, r$pearson, r$binary)) +
    plot_layout(heights = c(0.12, 1))
})
det_fig <- wrap_plots(det_blocks, ncol = 1) +
  plot_annotation(
    title = "EcoCommons reproduces our HSDM Vulpes vulpes projections (GLM · GAM · MARS · CTA)",
    subtitle = "Deterministic learners — each reproduces the book exactly (Pearson 1.000). Benchmark = our verbatim reproduction of Guisan, Thuiller & Zimmermann (2017). Maps: predicted suitability; scatter: reproduction (x) vs EcoCommons (y), 1:1 line, Pearson r.",
    theme = theme(plot.title = element_text(face = "bold", size = 13),
                  plot.subtitle = element_text(size = 8.5)))

ggsave(file.path(figdir, "ec_hsdm_vulpes_deterministic.png"), det_fig,
       width = 12, height = 11, dpi = 140, bg = "white")
cat("wrote ec_hsdm_vulpes_deterministic.png\n")
