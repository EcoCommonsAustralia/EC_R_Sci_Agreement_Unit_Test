# Paired per-model figure (3 columns), one row per algorithm:
#   1. CONTINUOUS surface  — our re-fit of Valavi's config, predicted across the NSW grid.
#   2. Valavi (2021) POINTS — Valavi's own published predictions at the 702 evaluation sites.
#   3. AGREEMENT scatter    — our raster value at each site (y) vs Valavi's published value (x),
#                             with the 1:1 line and per-model Pearson r.
# Columns 1-2 are spatial (coord_sf); column 3 is a 0-1 scatter, so the three are composed
# with patchwork (a single facet_grid can't mix coord_sf with a cartesian scatter).
suppressPackageStartupMessages({
  library(disdat); library(terra); library(sf); library(ggplot2); library(patchwork)
})

REGION <- "NSW"; SPID <- "nsw14"
models <- c("GLM", "GAM", "MaxEnt", "MARS", "RF", "BRT")   # row order
AGG    <- as.integer(Sys.getenv("AGG", "9"))                  # display down-sample

## ---- continuous surfaces: full-res for extraction, aggregated for display ----
r_full <- rast("valavi_nsw14_continuous_fullres_50k.tif")[[models]]
r_disp <- aggregate(r_full, fact = AGG, fun = "mean", na.rm = TRUE)
rdf <- as.data.frame(r_disp, xy = TRUE, na.rm = TRUE)
rlong <- do.call(rbind, lapply(models, function(m)
  data.frame(x = rdf$x, y = rdf$y, val = rdf[[m]], model = m)))
cat("display cells/model:", nrow(rdf), "| AGG =", AGG, "\n")

## ---- evaluation sites + Valavi's published point predictions ----
PDIR   <- file.path("Roozbeh_Valavi_2021", "Models_prediction")
files  <- c(GLM = "GLM/nsw14_glm.csv", GAM = "GAM/nsw14_gam.csv",
            MaxEnt = "MaxEnt/nsw14_maxent.csv",
            MARS = "MARS unweighted/nsw14_mars_unweighted.csv",
            RF = "RF/nsw14_rf.csv", BRT = "BRT/nsw14_brt.csv")
pa     <- disPa(REGION, group = "db")
coords <- data.frame(siteid = pa$siteid, x = pa$x, y = pa$y, obs = pa[[SPID]])

## our raster value at each site (full-res), aligned to coords row order
site_ras <- terra::extract(r_full, as.matrix(coords[, c("x", "y")]))
coords_r <- cbind(coords, site_ras[, models, drop = FALSE])

plong <- list(); scat <- list()
for (m in models) {
  p <- read.csv(file.path(PDIR, files[m]))
  # spatial points (Valavi published value at each site)
  d <- merge(coords, p[, c("siteid", "prediction")], by = "siteid")
  plong[[m]] <- data.frame(x = d$x, y = d$y, val = d$prediction, obs = d$obs, model = m)
  # agreement: our raster value (y) vs Valavi published (x)
  d2 <- merge(coords_r[, c("siteid", "obs", m)], p[, c("siteid", "prediction")], by = "siteid")
  names(d2)[names(d2) == m] <- "raster"
  scat[[m]] <- data.frame(valavi = d2$prediction, raster = d2$raster, obs = d2$obs, model = m)
}
plong <- do.call(rbind, plong); scat <- do.call(rbind, scat)

## per-model Pearson r for the scatter panels
rlab <- do.call(rbind, lapply(models, function(m) {
  s <- scat[scat$model == m, ]
  data.frame(model = m, r = cor(s$valavi, s$raster, use = "complete.obs"))
}))
rlab$lab <- sprintf("r = %.3f", rlab$r)

## ---- shared factor order so the three columns line up row-for-row ----
for (nm in c("rlong", "plong", "scat", "rlab")) {
  d <- get(nm); d$model <- factor(d$model, levels = models); assign(nm, d)
}
border <- disBorder(REGION)

base_theme <- theme_bw(base_size = 11) +
  theme(panel.grid = element_line(colour = "grey93"),
        plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
        plot.margin = margin(2, 3, 2, 3),
        legend.position = "none")

## column 1 — continuous surface (model names on the far-left strip)
pC <- ggplot() +
  geom_sf(data = border, fill = "grey96", colour = "grey55", linewidth = 0.25) +
  geom_raster(data = rlong, aes(x, y, fill = val)) +
  geom_sf(data = border, fill = NA, colour = "grey55", linewidth = 0.25) +
  scale_fill_viridis_c(name = "Predicted\nsuitability", limits = c(0, 1)) +
  facet_wrap(~ model, ncol = 1, strip.position = "left") +
  coord_sf(expand = FALSE) +
  labs(title = "Continuous surface\n(EC re-fit of Valavi)", x = NULL, y = NULL) +
  base_theme +
  theme(strip.background = element_rect(fill = "#eef5fb"),
        strip.text.y.left = element_text(angle = 0, face = "bold"),
        axis.text = element_blank(), axis.ticks = element_blank())

## column 2 — Valavi's published points (red rings = observed presences, with legend)
pP <- ggplot() +
  geom_sf(data = border, fill = "grey96", colour = "grey55", linewidth = 0.25) +
  geom_point(data = plong, aes(x, y, fill = val),
             shape = 21, size = 1.2, stroke = 0.1, colour = "grey25") +
  geom_point(data = subset(plong, obs == 1), aes(x, y, colour = "Observed presence"),
             shape = 21, size = 1.5, stroke = 0.5, fill = NA) +
  scale_fill_viridis_c(name = "Predicted\nsuitability", limits = c(0, 1)) +
  scale_colour_manual(name = NULL, values = c("Observed presence" = "red"),
                      guide = guide_legend(override.aes = list(
                        shape = 21, fill = NA, size = 3, stroke = 0.8))) +
  facet_wrap(~ model, ncol = 1) +
  coord_sf(expand = FALSE) +
  labs(title = "Valavi (2021)\npublished points", x = NULL, y = NULL) +
  base_theme +
  theme(strip.text = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), legend.position = "right")

## column 3 — agreement: our raster value (y) vs Valavi published (x)
pS <- ggplot(scat, aes(valavi, raster)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(shape = 21, size = 1.1, stroke = 0.1, fill = "#2c7fb8", colour = "grey25", alpha = 0.7) +
  geom_text(data = rlab, aes(x = 0.03, y = 0.97, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 3, fontface = "bold") +
  facet_wrap(~ model, ncol = 1) +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(title = "Valavi vs our raster\n(702 sites)", x = "Valavi published", y = "Our raster value") +
  base_theme +
  theme(strip.text = element_blank())

out <- (pC | pP | pS) +
  plot_layout(widths = c(0.8, 0.8, 1.15), guides = "collect") +
  plot_annotation(
    title = expression(paste("EcoCommons vs Valavi (2021) — ", italic("nsw14"), " (NSW)")),
    subtitle = "Continuous re-fit surface · Valavi's published points · site-level agreement (dashed = 1:1)",
    theme = theme(plot.title = element_text(face = "bold"))) &
  theme(legend.position = "right", legend.box.spacing = unit(2, "pt"))

ggsave("valavi_nsw14_paired_continuous_vs_points.png", out,
       width = 9, height = 14, dpi = 150)
cat("wrote valavi_nsw14_paired_continuous_vs_points.png\n")
print(rlab[, c("model", "lab")], row.names = FALSE)
