.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({library(npphen); library(npphenfast)}))
src <- deparse(npphen::PhenKplot)
i <- grep("image(", src, fixed = TRUE)[1]
src[i] <- paste("return(list(MAXY = MAXY, cum = h2d$cumDensity));", src[i])
grab <- eval(parse(text = src)); environment(grab) <- asNamespace("npphen")
data(phents, package = "npphen"); d <- as.Date(phents$dates)
png(tempfile(fileext = ".png"))
for (cs in list(list(1:929, 1), list(1:929, 2), list(1:400, 1), list(100:300, 2))) {
  i <- cs[[1]]; h <- cs[[2]]
  a <- grab(phents$NDVI[i], d[i], h, "DOY", "NDVI", c(0, 10000))
  b <- npphenfast:::.kplot_data(phents$NDVI[i], d[i], h, c(0, 10000), TRUE)
  cum <- matrix(b$cum, 365, 500); cum[is.nan(cum)] <- NA; my <- b$maxy; my[is.nan(my)] <- NA
  cat(sprintf("n=%d h=%d  MAXY identical %s | cumDensity NA equal %s, max|diff| %.2e\n", length(i), h,
      identical(as.numeric(a$MAXY), my), identical(is.na(a$cum), is.na(cum)), max(abs(a$cum - cum), na.rm = TRUE)))
  npphenfast::PhenKplot(phents$NDVI[i], d[i], h, "DOY", "NDVI", c(0, 10000))  # plotting path runs
}
invisible(dev.off())
