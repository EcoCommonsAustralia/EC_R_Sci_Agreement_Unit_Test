lib <- "/work/docker_sre/rlib_341"; dir.create(lib, showWarnings=FALSE, recursive=TRUE)
.libPaths(c(lib, .libPaths())); options(timeout=1800)
arch <- "https://cran.r-project.org/src/contrib/Archive"
# period-correct (2017, R 3.4.x) versions, in dependency order
pkgs <- c(
  TeachingDemos = "TeachingDemos/TeachingDemos_2.10.tar.gz",
  plotrix       = "plotrix/plotrix_3.6-5.tar.gz",
  Formula       = "Formula/Formula_1.2-2.tar.gz",
  plotmo        = "plotmo/plotmo_3.3.4.tar.gz",
  earth         = "earth/earth_4.5.1.tar.gz")
for (nm in names(pkgs)) {
  if (requireNamespace(nm, lib.loc=lib, quietly=TRUE)) { cat(nm,"already present\n"); next }
  f <- file.path(tempdir(), basename(pkgs[[nm]]))
  ok <- tryCatch({ download.file(file.path(arch, pkgs[[nm]]), f, quiet=TRUE); TRUE },
                 error=function(e) { cat("DL FAIL", nm, conditionMessage(e), "\n"); FALSE })
  if (ok) install.packages(f, repos=NULL, type="source", lib=lib)
  cat(nm, ":", requireNamespace(nm, lib.loc=lib, quietly=TRUE),
      if (requireNamespace(nm, lib.loc=lib, quietly=TRUE)) as.character(packageVersion(nm, lib.loc=lib)), "\n")
}
