lib <- Sys.getenv("EXTRA_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
library(rpart)
args <- commandArgs(trailingOnly = TRUE); tag <- if (length(args)>=1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work"); setwd(file.path(work, "docker_sre"))
d <- read.csv(file.path(work,"data/tabular/species/mammals_and_bioclim_table.csv"), row.names=1)
p <- c("bio3","bio7","bio11","bio12")
m <- rpart(VulpesVulpes ~ bio3+bio7+bio11+bio12, data=d, method="class",
           control=rpart.control(xval=10))
pred <- data.frame(cta = predict(m, d[,p], type="prob")[,2])
write.csv(pred, paste0("out_cta_", tag, ".csv"), row.names=FALSE)
cat("CTA under", R.version.string, "rpart", as.character(packageVersion("rpart")),
    "( tag", tag, ") range", round(range(pred$cta),4), "\n")
