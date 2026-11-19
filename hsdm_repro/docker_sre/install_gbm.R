# Install period-correct gbm 2.1.3 (2017) into a persistent library for R 3.4.1
lib <- "/work/docker_sre/rlib_341"
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(lib)
options(timeout = 900)
url <- "https://cran.r-project.org/src/contrib/Archive/gbm/gbm_2.1.3.tar.gz"
download.file(url, "/tmp/gbm.tar.gz", quiet = TRUE)
install.packages("/tmp/gbm.tar.gz", repos = NULL, type = "source", lib = lib)
ok <- requireNamespace("gbm", lib.loc = lib, quietly = TRUE)
cat("gbm installed:", ok, "version",
    as.character(packageVersion("gbm", lib.loc = lib)), "\n")
