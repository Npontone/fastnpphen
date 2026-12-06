.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({library(npphen); library(npphenfast)}))
source_lines <- readLines("compare_npphen.R"); eval(parse(text = source_lines[grep("^data[(]phents", source_lines, fixed=FALSE):grep("^cmp <-", source_lines)-1]))
set.seed(1)
tm <- function(f, k) { t <- system.time(for (i in 1:k) f())[3]; 1000*t/k }
labs <- c("MODIS 8-day n=929 (binned)", "16-day n<=460 (exact)", "8-day n>500 (binned)", "daily gappy season", "16-day NAs/out of rge", "short sparse")
for (k in 0:5) {
  cs <- make_case(k + 6*10); cs$h <- 1
  fR <- function() suppressWarnings(npphen::Phen(cs$x, cs$d, 1, "daily", cs$rge, plot=FALSE))
  fF <- function() suppressWarnings(npphenfast::Phen(cs$x, cs$d, 1, "daily", cs$rge, plot=FALSE))
  fFx <- function() suppressWarnings(npphenfast::Phen(cs$x, cs$d, 1, "daily", cs$rge, plot=FALSE, fast=TRUE))
  n <- length(cs$x); ref <- 1:floor(.6*n); ano <- (floor(.6*n)+1):n
  aR <- function() suppressWarnings(npphen::ExtremeAnom(cs$x, cs$d, 1, ref, ano, cs$rge))
  aF <- function() suppressWarnings(npphenfast::ExtremeAnom(cs$x, cs$d, 1, ref, ano, cs$rge))
  pr <- tm(fR, 3); pf <- tm(fF, 100); pfx <- tm(fFx, 100); ar <- tm(aR, 3); af <- tm(aF, 100)
  cat(sprintf("%-28s n=%4d | Phen R %6.0f ms  fast %5.2f ms (x%4.0f)  fast_exp %5.2f ms | ExtremeAnom R %6.0f ms  fast %5.2f ms (x%4.0f)\n",
      labs[k+1], n, pr, pf, pr/pf, pfx, ar, af, ar/af))
}
