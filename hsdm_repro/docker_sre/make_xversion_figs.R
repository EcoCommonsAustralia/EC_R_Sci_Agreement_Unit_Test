# Cross-R-version agreement figure, styled after
# notebook-blog/notebooks/sdm_agreement (valavi_nsw14_paired + geo_models).
# Layout per model: a full-width TITLE STRIP (algorithm + versions) on top, then
# three panels below: col1 old-R map | col2 new-R map (shared scale) | col3
# agreement scatter old(x) vs new(y), dashed 1:1 line, Pearson r. Continuous =
# viridis; binary (SRE) = green/grey. Observed occurrences overlaid as rings.
#
# Covers all eight HSDM learners across R 3.4.1 (2017) vs R 4.5.0 (2025), ordered
# by the determinism story: exact reproducers first, then the drifters.
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(ggnewscale)
})
here <- "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/hsdm_repro"
setwd(here)

d  <- read.csv("data/tabular/species/mammals_and_bioclim_table.csv", row.names = 1)
XY <- data.frame(X = d$X_WGS84, Y = d$Y_WGS84); y <- d$VulpesVulpes
oc <- function(f, col) read.csv(file.path("docker_sre", f))[[col]]

sre_o <- oc("out_pred_R341.csv","q0.025");     sre_n <- oc("out_pred_R450host.csv","q0.025")
glm_o <- oc("out_glm_R341.csv","glm");         glm_n <- oc("out_glm_R450host.csv","glm")
cta_o <- oc("out_cta_R341.csv","cta");         cta_n <- oc("out_cta_R450host.csv","cta")
mar_o <- oc("out_mars_R341.csv","mars");       mar_n <- oc("out_mars_R450host.csv","mars")
fda_o <- oc("out_fda_R341.csv","fda");         fda_n <- oc("out_fda_R450host.csv","fda")
gam_o <- oc("out_gam_R341.csv","gam");         gam_n <- oc("out_gam_R450host.csv","gam")
ann_o <- oc("out_ann_R341.csv","final");       ann_n <- oc("out_ann_R450host.csv","final")
ens_o <- oc("out_annens_R341.csv","ensemble"); ens_n <- oc("out_annens_R450host.csv","ensemble")
gbm_o <- oc("out_gbm_R341.csv","gbm");         gbm_n <- oc("out_gbm_R450host.csv","gbm")

GREEN <- "#1b7837"; GREY <- "grey80"; PRES <- "#d7191c"

set.seed(7)
obs <- rbind(
  data.frame(XY[sample(which(y == 1), 600), ], observed = "presence"),
  data.frame(XY[sample(which(y == 0), 600), ], observed = "absence"))
obs$observed <- factor(obs$observed, c("presence", "absence"))
ring_layer <- list(
  ggnewscale::new_scale_colour(),
  geom_point(data = obs, aes(X, Y, colour = observed), inherit.aes = FALSE,
             shape = 1, size = 0.55, stroke = 0.3, alpha = 0.75),
  scale_colour_manual(values = c(presence = PRES, absence = "grey35"),
                      name = "Observed",
                      guide = guide_legend(override.aes = list(size = 2.5, stroke = 0.8, alpha = 1))))

map_cont <- function(v, title) {
  ggplot(cbind(XY, v = v), aes(X, Y, colour = v)) +
    geom_point(size = 0.3, shape = 16) +
    scale_colour_viridis_c(limits = c(0, 1), name = "Predicted\nsuitability") +
    ring_layer +
    coord_fixed(1.1, expand = FALSE) + labs(title = title) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(size = 10, hjust = 0.5),
          legend.key.height = unit(18, "pt"), legend.key.width = unit(8, "pt"))
}
map_bin <- function(v, title) {
  ggplot(cbind(XY, v = factor(v, 0:1)), aes(X, Y, colour = v)) +
    geom_point(size = 0.3, shape = 16) +
    scale_colour_manual(values = c(`0` = GREY, `1` = GREEN),
                        labels = c("absence", "presence"), name = "Predicted", drop = FALSE,
                        guide = guide_legend(override.aes = list(size = 2))) +
    ring_layer +
    coord_fixed(1.1, expand = FALSE) + labs(title = title) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(size = 10, hjust = 0.5))
}
scat_cont <- function(o, n) {
  r <- cor(o, n)
  ggplot(data.frame(o = o, n = n, pres = factor(y, 0:1)),
         aes(o, n, colour = pres)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(size = 0.5, alpha = 0.35) +
    scale_colour_manual(values = c(`0` = "grey65", `1` = PRES),
                        labels = c("absence", "observed presence"), name = NULL) +
    annotate("text", x = 0.03, y = 0.97, hjust = 0, vjust = 1, fontface = 2,
             size = 3.4, label = sprintf("r = %.4f", r)) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "R 3.4.1 prediction", y = "R 4.5.0 prediction") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none", panel.grid.minor = element_blank())
}
scat_bin <- function(o, n) {
  agr <- mean(o == n) * 100
  set.seed(1)
  ggplot(data.frame(o = jitter(o, 0.6), n = jitter(n, 0.6), pres = factor(y, 0:1)),
         aes(o, n, colour = pres)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(size = 0.4, alpha = 0.25) +
    scale_colour_manual(values = c(`0` = "grey65", `1` = PRES), name = NULL) +
    annotate("text", x = 0.05, y = 0.95, hjust = 0, vjust = 1, fontface = 2,
             size = 3.4, label = sprintf("%.1f%% identical", agr)) +
    scale_x_continuous(breaks = 0:1) + scale_y_continuous(breaks = 0:1) +
    coord_equal(xlim = c(-0.25, 1.25), ylim = c(-0.25, 1.25)) +
    labs(x = "R 3.4.1 prediction", y = "R 4.5.0 prediction") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none", panel.grid.minor = element_blank())
}
strip <- function(txt) {
  ggplot() +
    annotate("text", 0, 0, label = txt, hjust = 0.5, vjust = 0.5,
             fontface = 2, size = 4.6) +
    theme_void() +
    theme(plot.background = element_rect(fill = "grey92", colour = NA),
          plot.margin = margin(2, 2, 2, 2))
}
block <- function(title, p1, p2, p3)
  strip(title) / (p1 | p2 | p3) + plot_layout(heights = c(0.10, 1))

# order: exact reproducers first (SRE, GLM, CTA, MARS, FDA), then the drifters
b_sre <- block("SRE (97.5% envelope)   ·   biomod2 3.3-7  vs  4.2-2",
               map_bin(sre_o, "R 3.4.1"), map_bin(sre_n, "R 4.5.0"), scat_bin(sre_o, sre_n))
b_glm <- block("GLM (logit)   ·   stats base 3.4.1  vs  4.5.0",
               map_cont(glm_o, "R 3.4.1"), map_cont(glm_n, "R 4.5.0"), scat_cont(glm_o, glm_n))
b_cta <- block("CTA (rpart, xval=10)   ·   rpart 4.1-11  vs  4.1-24",
               map_cont(cta_o, "R 3.4.1"), map_cont(cta_n, "R 4.5.0"), scat_cont(cta_o, cta_n))
b_mar <- block("MARS (earth, degree 1)   ·   earth 4.5.1  vs  5.3.5",
               map_cont(mar_o, "R 3.4.1"), map_cont(mar_n, "R 4.5.0"), scat_cont(mar_o, mar_n))
b_fda <- block("FDA (MARS)   ·   mda 0.4-9  vs  0.5-5",
               map_cont(fda_o, "R 3.4.1"), map_cont(fda_n, "R 4.5.0"), scat_cont(fda_o, fda_n))
b_gam <- block("GAM (default s())   ·   mgcv 1.8-17  vs  1.9-4   [only deterministic drift]",
               map_cont(gam_o, "R 3.4.1"), map_cont(gam_n, "R 4.5.0"), scat_cont(gam_o, gam_n))
b_ann <- block("ANN — single fit   ·   nnet 7.3-12  vs  7.3-20",
               map_cont(ann_o, "R 3.4.1"), map_cont(ann_n, "R 4.5.0"), scat_cont(ann_o, ann_n))
b_ens <- block("ANN — 15× ensemble   ·   nnet 7.3-12  vs  7.3-20",
               map_cont(ens_o, "R 3.4.1"), map_cont(ens_n, "R 4.5.0"), scat_cont(ens_o, ens_n))
b_gbm <- block("GBM   ·   gbm 2.1.3  vs  2.2.3",
               map_cont(gbm_o, "R 3.4.1"), map_cont(gbm_n, "R 4.5.0"), scat_cont(gbm_o, gbm_n))

fig <- wrap_plots(b_sre, b_glm, b_cta, b_mar, b_fda, b_gam, b_ann, b_ens, b_gbm,
                  ncol = 1, guides = "collect") +
  plot_annotation(
    title = "Cross-R-version reproducibility: eight HSDM learners, R 3.4.1 (2017) vs R 4.5.0 (2025)",
    subtitle = "Same data, config & seed. Exact reproducers (SRE·GLM·CTA·MARS·FDA) first; GAM drifts slightly (mgcv version); ANN single fit diverges, its ensemble recovers, GBM near-stable. Maps: predicted suitability + observed rings. Scatter: old(x) vs new(y), 1:1 line, Pearson r.",
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.subtitle = element_text(size = 9)))

ggsave("xversion_agreement.png", fig, width = 12, height = 25, dpi = 150, bg = "white")
cat("wrote xversion_agreement.png (9 learner blocks)\n")
