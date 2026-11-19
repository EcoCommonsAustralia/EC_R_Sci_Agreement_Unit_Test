lib <- Sys.getenv("EXTRA_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
args <- commandArgs(trailingOnly = TRUE); tag <- if (length(args)>=1) args[1] else "unknown"
work <- Sys.getenv("WORK", "/work"); setwd(file.path(work, "docker_sre"))
d <- read.csv(file.path(work,"data/tabular/species/mammals_and_bioclim_table.csv"), row.names=1)
p <- c("bio3","bio7","bio11","bio12")
m <- glm(VulpesVulpes ~ bio3+bio7+bio11+bio12, data=d, family=binomial)
pred <- data.frame(glm = predict(m, d[,p], type="response"))
write.csv(pred, paste0("out_glm_", tag, ".csv"), row.names=FALSE)
cat("GLM under", R.version.string, "( tag", tag, ") range", round(range(pred$glm),4), "\n")
