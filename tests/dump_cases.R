.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({library(npphen)}))
source_lines <- readLines("compare_npphen.R"); eval(parse(text = source_lines[grep("^data[(]phents", source_lines):grep("^cmp <-", source_lines)-1]))
set.seed(1)
con <- file("cases.bin", "wb")
writeBin(6L, con, size = 4)
for (k in 0:5) { cs <- make_case(k + 60); X <- na.omit(cbind(lubridate::yday(cs$d), cs$x))
  writeBin(nrow(X), con, size = 4); writeBin(as.double(cs$rge), con); writeBin(as.double(X[,1]), con); writeBin(as.double(X[,2]), con) }
close(con)
