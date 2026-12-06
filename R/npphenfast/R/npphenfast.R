# npphenfast: drop-in replacements for npphen 2.0.1, backed by a C++ DLL.
# Argument names, defaults, checks, return values (names, NA types) and plots
# follow npphen. Extra argument `fast` (default getOption("npphenfast.fast", TRUE))
# switches the exact-KDE path to an exp recurrence (faster, ~1e-14 relative error).

.FREQS <- c("daily", "8-days", "16-days", "bi-weekly", "monthly")
.FREQ_MSG <- "Invalid frequency. Must be one of: daily, 8-days, 16-days, bi-weekly or monthly"
.select_dgs <- function(f) switch(f,
  seq(1, 365, 1), seq(1, 365, 8), seq(1, 365, 16),
  c(1, 15, 32, 46, 60, 74, 91, 105, 121, 135, 152, 166, 182, 196, 213, 227, 244,
    258, 274, 288, 305, 319, 335, 349),
  c(15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349))

.npp_stop <- function(code, call) {
  r <- .C("npp_errmsg_R", as.integer(code), msg = strrep(" ", 300), NAOK = TRUE, PACKAGE = "npphenfast")
  stop(simpleError(trimws(r$msg), call))
}

.h_code <- function(h) if (isTRUE(h == 1)) 1L else if (isTRUE(h == 2)) 2L else 0L
.fast <- function(fast) as.integer(isTRUE(fast))
.threads <- function() as.integer(getOption("npphenfast.threads", 0L))

.ks_warnings <- function(warn, rge) {
  if (bitwAnd(warn, 1L)) warning(paste0("Points in x greater than xmax=c(365,", rge[2],
                                        ") have been excluded."), call. = FALSE)
  if (bitwAnd(warn, 2L)) warning(paste0("Points in x less than xmin=c(1,", rge[1],
                                        ") have been excluded."), call. = FALSE)
}

.na_fix <- function(v) { v[is.nan(v)] <- NA_real_; v }

Phen <- function(x, dates, h, frequency = "16-days", rge, plot = TRUE,
                 fast = getOption("npphenfast.fast", TRUE)) {
  if (length(rge) != 2) stop("rge must be a vector of length 2")
  if (rge[1] > rge[2]) stop("rge vector order must be minimum/maximum")
  if (length(dates) != length(x)) stop("N of dates and files do not match")
  fm <- match(frequency, .FREQS)
  if (is.na(fm)) stop(.FREQ_MSG)
  nGS <- c(365L, 46L, 23L, 24L, 12L)[fm]
  r <- .C("npp_phen", as.double(x), as.double(lubridate::yday(dates)), length(x),
          .h_code(h), as.integer(fm - 1L), as.double(rge), 1L, .fast(fast), .threads(),
          out = double(nGS), status = 0L, warn = 0L, NAOK = TRUE, PACKAGE = "npphenfast")
  if (r$status != 0L) .npp_stop(r$status, sys.call())
  if (bitwAnd(r$warn, 4L)) return(rep(NA, nGS))
  .ks_warnings(r$warn, rge)
  select_DGS <- .select_dgs(fm)
  Ref <- .na_fix(r$out)
  if (isTRUE(plot)) {
    id.label <- if (h == 1) "DOY" else "DGS"
    plot(select_DGS, Ref, xlab = id.label, ylab = "VI", font.lab = 2, type = "l")
    axis(1, at = seq(0, 365, 50))
  }
  names(Ref) <- select_DGS
  Ref
}

.kplot_data <- function(x, dates, h, rge, fast) {
  r <- .C("npp_phen_kplot", as.double(x), as.double(lubridate::yday(dates)), length(x),
          .h_code(h), as.double(rge), .fast(fast), .threads(), maxy = double(365),
          cum = double(365 * 500), na = 0L, status = 0L, warn = 0L, NAOK = TRUE, PACKAGE = "npphenfast")
  r
}

PhenKplot <- function(x, dates, h, xlab, ylab, rge,
                      fast = getOption("npphenfast.fast", TRUE)) {
  if (length(rge) != 2) stop("rge must be a vector of length 2")
  if (rge[1] > rge[2]) stop("rge vector order must be minimum/maximum")
  if (length(dates) != length(x)) stop("N of dates and files do not match")
  r <- .kplot_data(x, dates, h, rge, fast)
  if (r$status != 0L) .npp_stop(r$status, sys.call())
  if (r$na == 1L) return(rep(NA, 365))
  .ks_warnings(r$warn, rge)
  MAXY <- .na_fix(r$maxy)
  h2d <- list(x = seq(1, 365), y = seq(rge[1], rge[2], len = 500))
  h2d$cumDensity <- matrix(.na_fix(r$cum), nrow = 365, ncol = 500)
  image(h2d$x, h2d$y, h2d$cumDensity, xlab = xlab, ylab = ylab, font.lab = 2,
        breaks = c(0, 0.5, 0.75, 0.9, 0.95),
        col = grDevices::heat.colors(n = 4, alpha = 0.6))
  contour(h2d$x, h2d$y, h2d$cumDensity, levels = c(0, 0.5, 0.75, 0.9, 0.95), add = TRUE,
          col = grDevices::grey(0.25), labcex = 1)
  lines(seq(1, 365), MAXY, lwd = 3, col = "dark red")
}

ExtremeAnom <- function(x, dates, h, refp, anop, rge, output = "both", rfd = 0.9,
                        fast = getOption("npphenfast.fast", TRUE)) {
  if (length(rge) != 2) stop("rge must be a vector of length 2")
  if (rge[1] > rge[2]) stop("rge vector order must be minimum/maximum")
  if (length(dates) != length(x)) stop("N of dates and files do not match")
  if (length(x) < length(refp) | length(x) < length(anop))
    stop("Inconsistent anop or refp. Arguments refp and anop can't be grater than length(x)")
  om <- match(output, c("both", "anomalies", "rfd", "clean"))
  if (is.na(om)) stop("Invalid output. Must be 'both', 'anomalies', 'rfd' or 'clean'")
  ano.min <- min(anop); ano.max <- max(anop)
  ano.len <- ano.max - ano.min + 1
  if (min(refp) >= max(refp) | ano.min > ano.max)
    stop("for refp or anop, lower value > upper value")
  # always compute "both" and derive the other outputs exactly as npphen does
  r <- .C("npp_extreme_anom", as.double(x), as.double(lubridate::yday(dates)), length(x),
          .h_code(h), as.integer(c(min(refp), max(refp), length(refp))),
          as.integer(c(ano.min, ano.max, length(anop))), as.double(rge), 0L, as.double(rfd),
          .fast(fast), .threads(), out = double(2 * ano.len), out_len = 0L, status = 0L, warn = 0L,
          NAOK = TRUE, PACKAGE = "npphenfast")
  if (r$status != 0L) .npp_stop(r$status, sys.call())
  if (bitwAnd(r$warn, 4L)) return(rep(NA, if (output == "both") 2 * ano.len else ano.len))
  .ks_warnings(r$warn, rge)
  v <- .na_fix(r$out)
  Anoma <- v[seq_len(ano.len)]
  names(Anoma) <- paste("anom", dates[ano.min:ano.max], sep = "_")
  AnomRFDPerc <- v[ano.len + seq_len(ano.len)]
  names(AnomRFDPerc) <- paste("rfd", dates[ano.min:ano.max], sep = "_")
  rfd <- rfd * 100
  if (output == "both") return(c(Anoma, AnomRFDPerc))
  if (output == "anomalies") return(Anoma)
  if (output == "rfd") return(AnomRFDPerc)
  if (rfd == 0) stop("For output = clean, rfd should be a value between 0 - 0.99")
  p <- which(AnomRFDPerc >= rfd | is.na(AnomRFDPerc))
  aa <- rep(NA, ano.len)
  for (i in p) aa[i] <- Anoma[i]
  names(aa) <- dates[ano.min:ano.max]
  aa
}

# Raster versions. nCluster is the number of threads (default: all cores).
.map_blocks <- function(s, outname, datatype, nout, lnames, fun) {
  out <- terra::rast(s, nlyrs = nout)
  names(out) <- lnames
  b <- terra::writeStart(out, filename = outname, overwrite = TRUE,
                         wopt = list(datatype = datatype, names = lnames))
  terra::readStart(s)
  on.exit(terra::readStop(s), add = TRUE)
  for (i in seq_len(b$n)) {
    v <- terra::readValues(s, row = b$row[i], nrows = b$nrows[i], col = 1,
                           ncols = terra::ncol(s), mat = TRUE)
    res <- fun(v)
    terra::writeValues(out, matrix(.na_fix(res), ncol = nout), b$row[i], b$nrows[i])
  }
  terra::writeStop(out)
}

PhenMap <- function(s, dates, h, frequency = "16-days", nCluster, outname, datatype, rge,
                    fast = getOption("npphenfast.fast", TRUE)) {
  if (length(rge) != 2) stop("rge must be a vector of length 2")
  if (rge[1] > rge[2]) stop("rge vector order must be minimum/maximum")
  if (length(dates) != terra::nlyr(s)) stop("N of dates and files do not match")
  fm <- match(frequency, .FREQS)
  if (is.na(fm)) stop(.FREQ_MSG)
  nGS <- c(365L, 46L, 23L, 24L, 12L)[fm]
  nth <- if (missing(nCluster)) 0L else as.integer(nCluster)
  doy <- as.double(lubridate::yday(dates))
  hc <- .h_code(h)
  .map_blocks(s, outname, datatype, nGS, as.character(.select_dgs(fm)), function(v) {
    r <- .C("npp_phen_map", as.double(v), nrow(v), ncol(v), doy, hc, as.integer(fm - 1L),
            as.double(rge), nth, .fast(fast), out = double(nrow(v) * nGS), status = 0L,
            cell = 0L, NAOK = TRUE, PACKAGE = "npphenfast")
    if (r$status != 0L) .npp_stop(r$status, sys.call(-1))
    r$out
  })
}

ExtremeAnoMap <- function(s, dates, h, refp, anop, rge, output = "both", rfd = 0.9,
                          nCluster, outname, datatype,
                          fast = getOption("npphenfast.fast", TRUE)) {
  if (length(rge) != 2) stop("rge must be a vector of length 2")
  if (rge[1] > rge[2]) stop("rge vector order must be minimum/maximum")
  if (length(dates) != terra::nlyr(s)) stop("N of dates and files do not match")
  if (terra::nlyr(s) < length(refp) | terra::nlyr(s) < length(anop))
    stop("Inconsistent anop or refp. Arguments refp and anop can't be grater than length(x)")
  om <- match(output, c("both", "anomalies", "rfd", "clean"))
  if (is.na(om)) stop("Invalid output. Must be 'both', 'anomalies', 'rfd' or 'clean'")
  ano.min <- min(anop); ano.max <- max(anop); ano.len <- ano.max - ano.min + 1
  if (min(refp) >= max(refp) | ano.min > ano.max)
    stop("for refp or anop, lower value > upper value")
  if (output == "clean" && rfd * 100 == 0)
    stop("For output = clean, rfd should be a value between 0 - 0.99")
  nout <- if (output == "both") 2 * ano.len else ano.len
  dd <- dates[ano.min:ano.max]
  lnames <- switch(output,
    both = c(paste("anom", dd, sep = "_"), paste("rfd", dd, sep = "_")),
    anomalies = paste("anom", dd, sep = "_"), rfd = paste("rfd", dd, sep = "_"),
    clean = as.character(dd))
  nth <- if (missing(nCluster)) 0L else as.integer(nCluster)
  doy <- as.double(lubridate::yday(dates))
  hc <- .h_code(h)
  .map_blocks(s, outname, datatype, nout, lnames, function(v) {
    r <- .C("npp_extreme_ano_map", as.double(v), nrow(v), ncol(v), doy, hc,
            as.integer(c(min(refp), max(refp), length(refp))),
            as.integer(c(ano.min, ano.max, length(anop))), as.double(rge),
            as.integer(om - 1L), as.double(rfd), nth, .fast(fast),
            out = double(nrow(v) * nout), status = 0L, cell = 0L, NAOK = TRUE, PACKAGE = "npphenfast")
    if (r$status != 0L) .npp_stop(r$status, sys.call(-1))
    r$out
  })
}

# Internals exposed for validation against ks
npp_hpi <- function(x) {
  x <- as.matrix(x)
  r <- .C("npp_hpi", as.double(x[, 1]), as.double(x[, 2]), nrow(x), H = double(4),
          status = 0L, NAOK = TRUE, PACKAGE = "npphenfast")
  if (r$status != 0L) .npp_stop(r$status, sys.call())
  matrix(r$H, 2, 2)
}

npp_kde <- function(x, H, rge, fast = FALSE, threads = 1L) {
  x <- as.matrix(x)
  r <- .C("npp_kde", as.double(x[, 1]), as.double(x[, 2]), nrow(x), as.double(H),
          as.double(rge), .fast(fast), as.integer(threads), est = double(365 * 500), status = 0L, warn = 0L,
          NAOK = TRUE, PACKAGE = "npphenfast")
  if (r$status != 0L) .npp_stop(r$status, sys.call())
  matrix(r$est, 365, 500)
}
