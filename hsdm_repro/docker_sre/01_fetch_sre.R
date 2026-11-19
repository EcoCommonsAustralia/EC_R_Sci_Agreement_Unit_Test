# Download the period-correct biomod2 source tarball and inspect sre()
options(timeout = 600)
setwd("/work/docker_sre")

# List archived versions + release dates
h <- readLines(url("https://cran.r-project.org/src/contrib/Archive/biomod2/"))
rows <- grep("biomod2_.*tar\\.gz", h, value = TRUE)
cat("=== available biomod2 archive tarballs ===\n")
for (r in rows) {
  ver  <- sub('.*(biomod2_[0-9.-]+\\.tar\\.gz).*', '\\1', r)
  date <- regmatches(r, regexpr("[0-9]{4}-[0-9]{2}-[0-9]{2}", r))
  cat(sprintf("%-28s %s\n", ver, date))
}

# The book was published 2017-09-14; grab 3.3-7 (the release current at that time)
tarball <- "biomod2_3.3-7.tar.gz"
url <- paste0("https://cran.r-project.org/src/contrib/Archive/biomod2/", tarball)
cat("\nDownloading", tarball, "...\n")
download.file(url, tarball, quiet = TRUE)
cat("size:", file.info(tarball)$size, "bytes\n")

# Extract and locate the sre definition
untar(tarball, exdir = "biomod2_src")
rfiles <- list.files("biomod2_src/biomod2/R", full.names = TRUE)
hit <- rfiles[sapply(rfiles, function(f) any(grepl("^sre[ ]*(<-|=)|^sre <- function|\"sre\"", readLines(f, warn = FALSE))))]
cat("\n=== files defining sre ===\n"); print(hit)
cat("\n=== DESCRIPTION Imports/Depends ===\n")
desc <- readLines("biomod2_src/biomod2/DESCRIPTION")
cat(grep("Depends|Imports|^ ", desc, value = TRUE), sep = "\n")
