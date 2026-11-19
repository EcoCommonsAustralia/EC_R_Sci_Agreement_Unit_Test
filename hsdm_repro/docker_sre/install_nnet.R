# Install a specific nnet version into a target library.
# args: <version> <lib>
a <- commandArgs(trailingOnly = TRUE); ver <- a[1]; lib <- a[2]
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
options(timeout = 900)
tb <- paste0("nnet_", ver, ".tar.gz")
urls <- c(paste0("https://cran.r-project.org/src/contrib/", tb),
          paste0("https://cran.r-project.org/src/contrib/Archive/nnet/", tb))
for (u in urls) {
  ok <- tryCatch({ download.file(u, "/tmp/nnet.tar.gz", quiet = TRUE)
                   file.info("/tmp/nnet.tar.gz")$size > 1000 }, error = function(e) FALSE)
  if (isTRUE(ok)) { cat("got", u, "\n"); break }
}
install.packages("/tmp/nnet.tar.gz", repos = NULL, type = "source", lib = lib)
cat("installed nnet", as.character(packageVersion("nnet", lib.loc = lib)), "into", lib, "\n")
