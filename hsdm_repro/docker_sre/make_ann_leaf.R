# ANN "leaf" (lens) shape: cross-version scatter + disagreement-by-band inset.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
setwd("/Users/xiangzhaoqcif/dev/hsdm/hsdm")

o <- read.csv("docker_sre/out_ann_R341.csv")$final
n <- read.csv("docker_sre/out_ann_R450host.csv")$final
y <- read.csv("data/tabular/species/mammals_and_bioclim_table.csv", row.names = 1)$VulpesVulpes

# (a) the leaf scatter
leaf <- ggplot(data.frame(o, n, pres = factor(y, 0:1)), aes(o, n, colour = pres)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(size = 0.7, alpha = 0.4) +
  annotate("text", 0.03, 0.97, hjust = 0, vjust = 1, fontface = 2, size = 3.6,
           label = sprintf("r = %.3f", cor(o, n))) +
  scale_colour_manual(values = c(`0` = "grey60", `1` = "#d7191c"),
                      labels = c("absence", "presence"), name = "Observed") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "ANN prediction — R 3.4.1", y = "ANN prediction — R 4.5.0",
       title = "ANN cross-version scatter — the \"leaf\" (lens) shape",
       subtitle = "Pinched where predictions saturate (0 and 1), fat where they are uncertain (~0.5)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = c(0.88, 0.18), legend.background = element_rect(fill = "white", colour = NA))

# (b) disagreement by suitability band
mid <- (o + n) / 2
band <- cut(mid, seq(0, 1, 0.1), include.lowest = TRUE)
agg <- aggregate(abs(o - n), list(band = band), mean)
bar <- ggplot(agg, aes(band, x)) +
  geom_col(fill = "#3182bd") +
  labs(x = "predicted suitability band  (mean of the two versions)",
       y = "mean |R3.4.1 − R4.5.0|",
       title = "Disagreement peaks in the uncertain mid-range") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

fig <- leaf / bar + plot_layout(heights = c(1.7, 1))
ggsave("ann_leaf.png", fig, width = 7, height = 9, dpi = 140, bg = "white")
cat("wrote ann_leaf.png\n")
