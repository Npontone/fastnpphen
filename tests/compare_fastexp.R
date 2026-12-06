# Compare npphenfast against npphen on a suite of series.
# Run: "C:/Program Files/R/R-4.5.2/bin/Rscript.exe" tests/compare_npphen.R [ncases]
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.5"), .libPaths()))
suppressWarnings(suppressPackageStartupMessages({
  library(npphen); library(npphenfast)
}))
args <- commandArgs(trailingOnly = TRUE)
NC <- if (length(args)) as.integer(args[1]) else 60
set.seed(2026); options(npphenfast.fast = TRUE)

data(phents, package = "npphen")
base_dates <- as.Date(phents$dates)

make_case <- function(k) {
  type <- k %% 6
  if (type == 0) {                                   # the bundled MODIS pixel (+noise)
    x <- phents$NDVI + round(rnorm(929, 0, 100)); d <- base_dates; rge <- c(0, 10000)
  } else if (type == 1) {                            # 16-day, ~20 y, n < 500 -> exact KDE
    d <- seq(as.Date("2001-01-01"), by = "16 days", length.out = sample(200:460, 1))
    x <- 5000 + 2500 * sin(2 * pi * (lubridate::yday(d) - 80) / 365) + rnorm(length(d), 0, 500)
    rge <- c(0, 10000)
  } else if (type == 2) {                            # 8-day, n > 500 -> binned KDE
    d <- seq(as.Date("2000-02-18"), by = "8 days", length.out = sample(520:1000, 1))
    x <- 0.45 + 0.3 * cos(2 * pi * (lubridate::yday(d) - 200) / 365) + rnorm(length(d), 0, 0.06)
    rge <- c(-0.2, 1)
  } else if (type == 3) {                            # daily, one gappy season (TOMST-like)
    d <- seq(as.Date("2025-08-25"), as.Date("2026-05-29"), by = "day")
    x <- 2500 + 600 * tanh((as.numeric(d - d[1]) - 60) / 10) + rnorm(length(d), 0, 80)
    x[lubridate::month(d) %in% c(12, 1, 2, 3)] <- NA
    rge <- c(0, 4000)
  } else if (type == 4) {                            # values partly outside rge, NAs
    d <- seq(as.Date("2003-01-01"), by = "16 days", length.out = 400)
    x <- 3000 + 3000 * sin(2 * pi * lubridate::yday(d) / 365) + rnorm(400, 0, 700)
    x[sample(400, 60)] <- NA
    rge <- c(500, 6000)
  } else {                                           # short, sparse
    d <- sort(sample(seq(as.Date("2015-01-01"), as.Date("2020-12-31"), by = "day"), sample(40:150, 1)))
    x <- 50 + 20 * sin(2 * pi * lubridate::yday(d) / 365) + rnorm(length(d), 0, 5)
    rge <- c(0, 100)
  }
  list(x = x, d = d, rge = rge, h = sample(1:2, 1),
       freq = sample(c("daily", "8-days", "16-days", "monthly"), 1))
}

cmp <- function(a, b) {
  same_na <- identical(is.na(a), is.na(b))
  ok <- !is.na(a) & !is.na(b)
  list(identical = identical(a, b), same_na = same_na,
       n_val_diff = sum(a[ok] != b[ok]), n = length(a), maxabs = if (any(ok)) max(abs(a[ok] - b[ok])) else 0)
}

res <- list(); tR <- tF <- 0
for (k in seq_len(NC)) {
  cs <- make_case(k)
  n <- length(cs$x)
  # Phen
  t0 <- proc.time()[3]
  a <- tryCatch(suppressWarnings(npphen::Phen(cs$x, cs$d, cs$h, cs$freq, cs$rge, plot = FALSE)), error = function(e) paste("ERR", conditionMessage(e)))
  t1 <- proc.time()[3]
  b <- tryCatch(suppressWarnings(npphenfast::Phen(cs$x, cs$d, cs$h, cs$freq, cs$rge, plot = FALSE)), error = function(e) paste("ERR", conditionMessage(e)))
  t2 <- proc.time()[3]
  tR <- tR + (t1 - t0); tF <- tF + (t2 - t1)
  if (is.character(a) || is.character(b)) {
    res[[length(res) + 1]] <- data.frame(case = k, fun = "Phen", n = n, h = cs$h, identical = identical(a, b), same_na = NA, n_val_diff = NA, len = NA, maxabs = NA, note = paste(a[1], "|", b[1]))
  } else {
    cc <- cmp(a, b)
    res[[length(res) + 1]] <- data.frame(case = k, fun = "Phen", n = n, h = cs$h, identical = cc$identical, same_na = cc$same_na, n_val_diff = cc$n_val_diff, len = cc$n, maxabs = cc$maxabs, note = "")
  }
  # ExtremeAnom: first ~60% reference, rest anomaly
  ref <- 1:floor(0.6 * n); ano <- (floor(0.6 * n) + 1):n
  for (out in c("both", "clean")) {
    t0 <- proc.time()[3]
    a <- tryCatch(suppressWarnings(npphen::ExtremeAnom(cs$x, cs$d, cs$h, ref, ano, cs$rge, output = out)), error = function(e) paste("ERR", conditionMessage(e)))
    t1 <- proc.time()[3]
    b <- tryCatch(suppressWarnings(npphenfast::ExtremeAnom(cs$x, cs$d, cs$h, ref, ano, cs$rge, output = out)), error = function(e) paste("ERR", conditionMessage(e)))
    t2 <- proc.time()[3]
    tR <- tR + (t1 - t0); tF <- tF + (t2 - t1)
    if (is.character(a) || is.character(b)) {
      res[[length(res) + 1]] <- data.frame(case = k, fun = paste0("Anom-", out), n = n, h = cs$h, identical = identical(a, b), same_na = NA, n_val_diff = NA, len = NA, maxabs = NA, note = paste(a[1], "|", b[1]))
    } else {
      cc <- cmp(a, b)
      res[[length(res) + 1]] <- data.frame(case = k, fun = paste0("Anom-", out), n = n, h = cs$h, identical = cc$identical, same_na = cc$same_na, n_val_diff = cc$n_val_diff, len = cc$n, maxabs = cc$maxabs, note = "")
    }
  }
}
res <- do.call(rbind, res)
write.csv(res, "compare_results_fastexp.csv", row.names = FALSE)
cat(sprintf("calls: %d   identical: %d   not identical: %d\n", nrow(res), sum(res$identical), sum(!res$identical)))
print(res[!res$identical, ], row.names = FALSE)
cat(sprintf("total time  npphen: %.1f s   npphenfast: %.2f s   speedup x%.0f\n", tR, tF, tR / tF))
