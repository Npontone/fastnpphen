.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings({library(ks); library(npphenfast)})
data(phents, package = "npphen")
set.seed(42)
mk <- function(n, yrs) { d <- sample(1:365, n, TRUE); cbind(d, 4000 + 2500*sin(2*pi*(d-30)/365) + rnorm(n, 0, 400)) }
cases <- list(phen_all = na.omit(cbind(lubridate::yday(as.Date(phents$dates)), phents$NDVI)),
              phen_300 = na.omit(cbind(lubridate::yday(as.Date(phents$dates)), phents$NDVI))[1:300,],
              syn200 = mk(200), syn499 = mk(499), syn501 = mk(501), syn2000 = mk(2000))
for (nm in names(cases)) {
  X <- cases[[nm]]
  H1 <- Hpi(X); H2 <- npp_hpi(X)
  H1[1,2] <- H1[2,1]; H2[1,2] <- H2[2,1]
  K1 <- kde(X, H = H1, xmin = c(1, 0), xmax = c(365, 10000), gridsize = c(365, 500))$estimate
  K2 <- npp_kde(X, H1, c(0, 10000), fast = FALSE, threads = 4)
  cat(sprintf("%-9s n=%4d  Hpi max rel diff %.2e | kde max|diff|/max %.2e\n", nm, nrow(X),
      max(abs(H1 - H2) / abs(H1)), max(abs(K1 - K2)) / max(K1)))
}
