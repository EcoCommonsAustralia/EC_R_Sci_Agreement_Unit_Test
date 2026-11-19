# Spatial prediction map for Valavi's nsw14 models.
# disdat ships no rasters, so we map predicted suitability at the 702 evaluation
# sites (x/y from disPa) over the NSW region border, using Valavi's actual
# published predictions (Models_prediction/). Presence sites are ringed.
suppressPackageStartupMessages({library(disdat); library(ggplot2); library(sf)})

REGION <- "NSW"; SPID <- "nsw14"
PDIR   <- file.path("Roozbeh_Valavi_2021", "Models_prediction")
border <- disBorder(REGION)
pa     <- disPa(REGION, group = "db")          # siteid, x, y, nsw14 (0/1)
coords <- data.frame(siteid = pa$siteid, x = pa$x, y = pa$y, obs = pa[[SPID]])

files <- c("GLM" = "GLM/nsw14_glm.csv",
           "MaxEnt" = "MaxEnt/nsw14_maxent.csv",
           "MaxNet" = "MaxNet/nsw14_maxnet.csv",
           "MARS" = "MARS unweighted/nsw14_mars_unweighted.csv",
           "RF" = "RF/nsw14_rf.csv",
           "BRT" = "BRT/nsw14_brt.csv")

long <- do.call(rbind, lapply(names(files), function(m) {
  p <- read.csv(file.path(PDIR, files[m]))
  d <- merge(coords, p[, c("siteid", "prediction")], by = "siteid")
  d$model <- m; d
}))
long$model <- factor(long$model, levels = names(files))

p <- ggplot() +
  geom_sf(data = border, fill = "grey96", colour = "grey55", linewidth = 0.3) +
  geom_point(data = long, aes(x, y, fill = prediction),
             shape = 21, size = 1.5, stroke = 0.15, colour = "grey30") +
  # ring the true presence sites
  geom_point(data = subset(long, obs == 1), aes(x, y),
             shape = 21, size = 1.7, stroke = 0.5, colour = "red", fill = NA) +
  scale_fill_viridis_c(name = "Predicted\nsuitability", limits = c(0, 1)) +
  facet_wrap(~ model, ncol = 3) +
  coord_sf(expand = FALSE) +
  labs(title = expression(paste("Valavi (2021) SDM predictions — species ",
                                 italic("nsw14"), " (NSW, Australia)")),
       subtitle = "Suitability at 702 evaluation sites; red rings = observed presences",
       x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_line(colour = "grey92"),
        strip.background = element_rect(fill = "#eef5fb"),
        strip.text = element_text(face = "bold"))

ggsave("valavi_nsw14_prediction_maps.png", p, width = 11, height = 8, dpi = 140)
cat("wrote valavi_nsw14_prediction_maps.png\n")
