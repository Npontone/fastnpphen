.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({library(npphen); library(npphenfast); library(ks)}))
data(phents, package="npphen"); d <- as.Date(phents$dates); x <- phents$NDVI
X <- na.omit(cbind(lubridate::yday(d), x))
tm <- function(expr, k) { t <- system.time(for (i in 1:k) expr)[3]; 1000*t/k }
for (cs in list(list("exact n=400", 1:400), list("binned n=898", 1:929))) {
  i <- cs[[2]]; Xi <- na.omit(cbind(lubridate::yday(d[i]), x[i]))
  H <- npp_hpi(Xi)
  cat(sprintf("%-13s hpi %.2f ms | kde %.2f ms | kde fast %.2f ms | Phen %.2f ms | Phen fast %.2f ms | ExtremeAnom %.2f ms | R Phen %.0f ms\n", cs[[1]],
    tm(npp_hpi(Xi), 20), tm(npp_kde(Xi, H, c(0,10000)), 20), tm(npp_kde(Xi, H, c(0,10000), fast=TRUE), 20),
    tm(npphenfast::Phen(x[i], d[i], 1, "16-days", c(0,10000), plot=FALSE), 20),
    tm(npphenfast::Phen(x[i], d[i], 1, "16-days", c(0,10000), plot=FALSE, fast=TRUE), 20),
    tm(npphenfast::ExtremeAnom(x[i], d[i], 1, 1:floor(length(i)*.6), (floor(length(i)*.6)+1):length(i), c(0,10000)), 20),
    tm(npphen::Phen(x[i], d[i], 1, "16-days", c(0,10000), plot=FALSE), 3)))
}
