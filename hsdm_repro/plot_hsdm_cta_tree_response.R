# Provenance: CTA classification tree (book Fig 11.1) + response curves (book Fig 11.3)
# for the HSDM Vulpes vulpes agreement test. Fits the book's rpart(method="class",
# xval=10) on bio3/bio7/bio11/bio12 and writes two figures into this repo:
#   hsdm_cta_tree.png      — the fitted tree (8 leaves = the 8 distinct predictions)
#   hsdm_cta_response.png  — P(presence) as each predictor varies (others at mean)
# Run with any R that has rpart, rpart.plot, ggplot2. Data lives in hsdm_repro/data/.
hsdm <- "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/hsdm_repro/data"
figdir <- "/Users/xiangzhaoqcif/dev/EC_R_Sci_Agreement_Unit_Test/hsdm_repro"
preds <- c("bio3","bio7","bio11","bio12")
d <- read.csv(file.path(hsdm,"tabular/species/mammals_and_bioclim_table.csv"), row.names=1)
form <- as.formula(paste("VulpesVulpes ~", paste(preds, collapse=" + ")))
RP <- rpart(form, data=d, method="class", control=rpart.control(xval=10))

## ---- 1. classification tree (book Fig 11.1) ----
png(file.path(figdir,"hsdm_cta_tree.png"), width=1100, height=800, res=140)
rpart.plot(RP, type=2, extra=104, box.palette="Greens", branch=0.5,
           main="HSDM CTA classification tree — Vulpes vulpes (rpart, method='class')",
           cex.main=0.9, fallen.leaves=TRUE, tweak=1.05)
dev.off()
cat("wrote hsdm_cta_tree.png | leaves:", sum(RP$frame$var=="<leaf>"), "\n")

## ---- 2. response curves (book Fig 11.3): vary each predictor over its range,
##         holding the others at their mean -> P(presence) ----
means <- colMeans(d[,preds])
rc <- do.call(rbind, lapply(preds, function(v){
  grid <- seq(min(d[[v]]), max(d[[v]]), length.out=400)
  nd <- as.data.frame(matrix(rep(means, each=length(grid)), ncol=length(preds)))
  names(nd) <- preds; nd[[v]] <- grid
  data.frame(var=v, x=grid, p=predict(RP, nd, type="prob")[,2])
}))
rc$var <- factor(rc$var, levels=preds)
g <- ggplot(rc, aes(x, p)) + geom_line(colour="#1b7837", linewidth=0.9) +
  facet_wrap(~var, scales="free_x", nrow=1) +
  labs(title="HSDM CTA response curves — Vulpes vulpes",
       subtitle="Predicted P(presence) as each predictor varies over its range (others held at mean). Step shape = piecewise-constant tree.",
       x=NULL, y="prob. of occurrence") +
  ylim(0,1) + theme_minimal(base_size=11) +
  theme(plot.subtitle=element_text(size=8.5), panel.grid.minor=element_blank())
ggsave(file.path(figdir,"hsdm_cta_response.png"), g, width=12, height=3.4, dpi=140, bg="white")
cat("wrote hsdm_cta_response.png\n")
