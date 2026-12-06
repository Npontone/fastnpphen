.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({library(npphen); library(npphenfast); library(terra)}))
td <- file.path(tempdir(), "maps"); dir.create(td, showWarnings = FALSE)
data(phents, package = "npphen"); dates <- as.Date(phents$dates)
s <- unwrap(readRDS(system.file("extdata", "MegaDrought_spatRast.rda", package = "npphen")))
cat("raster", dim(s), "\n")
chk <- function(tag, fR, fF) {
  t0 <- proc.time()[3]; fR(); t1 <- proc.time()[3]; fF(); t2 <- proc.time()[3]
  a <- rast(file.path(td, paste0(tag, "_R.tif"))); b <- rast(file.path(td, paste0(tag, "_F.tif")))
  va <- values(a); vb <- values(b)
  cat(sprintf("%-14s layers %d/%d names equal %s | identical values %s (NA pattern %s, max|diff| %.3g) | R %.1f s, fast %.2f s\n",
      tag, nlyr(a), nlyr(b), identical(names(a), names(b)), identical(va, vb), identical(is.na(va), is.na(vb)),
      suppressWarnings(max(abs(va - vb), na.rm = TRUE)), t1 - t0, t2 - t1))
}
chk("phenmap", function() PhenMap_R <- npphen::PhenMap(s, dates, 1, "16-days", 2, file.path(td, "phenmap_R.tif"), "FLT8S", c(0, 10000)),
               function() npphenfast::PhenMap(s, dates, 1, "16-days", 2, file.path(td, "phenmap_F.tif"), "FLT8S", c(0, 10000)))
chk("anomap", function() npphen::ExtremeAnoMap(s, dates, 2, 1:423, 424:929, c(0, 10000), "both", 0.9, 2, file.path(td, "anomap_R.tif"), "FLT8S"),
              function() npphenfast::ExtremeAnoMap(s, dates, 2, 1:423, 424:929, c(0, 10000), "both", 0.9, 2, file.path(td, "anomap_F.tif"), "FLT8S"))
chk("anomap_clean", function() npphen::ExtremeAnoMap(s, dates, 1, 1:423, 424:929, c(0, 10000), "clean", 0.9, 2, file.path(td, "anomap_clean_R.tif"), "FLT8S"),
              function() npphenfast::ExtremeAnoMap(s, dates, 1, 1:423, 424:929, c(0, 10000), "clean", 0.9, 2, file.path(td, "anomap_clean_F.tif"), "FLT8S"))
