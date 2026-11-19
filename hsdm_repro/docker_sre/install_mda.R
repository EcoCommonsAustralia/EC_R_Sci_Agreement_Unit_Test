# Install period-correct mda 0.4-9 (2017) into the persistent R 3.4.1 library.
lib <- "/work/docker_sre/rlib_341"
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(lib); options(timeout = 900)
url <- "https://cran.r-project.org/src/contrib/Archive/mda/mda_0.4-9.tar.gz"
download.file(url, "/tmp/mda.tar.gz", quiet = TRUE)
install.packages("/tmp/mda.tar.gz", repos = NULL, type = "source", lib = lib)
cat("mda installed:", requireNamespace("mda", lib.loc = lib, quietly = TRUE),
    "version", as.character(packageVersion("mda", lib.loc = lib)), "\n")
