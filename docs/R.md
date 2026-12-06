# npphenfast: R reference

`npphenfast` replaces npphen 2.0.1. Each function takes the same arguments as its
npphen counterpart and returns the same values, names, errors, warnings and plots. The
only additions are an optional `fast` argument and two package options. The npphen help
pages (`?npphen::Phen` and the others) remain the authoritative description of the
method. This page summarises the functions and documents what differs.

```r
library(npphenfast)
```

## Shared arguments

| Argument | Meaning |
|---|---|
| `x` | Numeric vector of vegetation-index values (for example NDVI × 10000). `NA` marks a missing value. |
| `dates` | Vector of `Date` values, one per element of `x` (or one per raster layer). Converted with `lubridate::yday()`. |
| `h` | Hemisphere. `1` = Northern Hemisphere, where the season starts on 1 January. `2` = Southern Hemisphere, where the season starts on 1 July. |
| `frequency` | Sampling frequency of the output curve: `"daily"`, `"8-days"`, `"16-days"` (default), `"bi-weekly"` or `"monthly"`. |
| `rge` | `c(min, max)`: the range of the vegetation index. The KDE grid spans this range. Observations outside it are dropped, with a warning. |
| `refp`, `anop` | Integer index vectors into `x` (or into the raster layers) for the **reference** period and the **anomaly** period. |
| `rfd` | Threshold on the reference frequency distribution, in 0–0.99 (default `0.9`). It is used by `output = "clean"`. |
| `fast` | *npphenfast only.* `TRUE` (default) uses an exponential recurrence on the exact-KDE path (about 1e-14 relative error). `FALSE` evaluates `exp` in every cell, as ks does. Both gave identical npphen outputs in all tests. Defaults to `getOption("npphenfast.fast", TRUE)`. |

## Options

```r
options(npphenfast.threads = 4)   # threads used *within* one series (0 = all cores; default 0)
options(npphenfast.fast = FALSE)  # default for the `fast` argument
```

`npphenfast.threads` affects `Phen`, `PhenKplot` and `ExtremeAnom`. The map functions use
`nCluster` instead.

## Single series

### `Phen(x, dates, h, frequency = "16-days", rge, plot = TRUE, fast)`

Estimates the annual reference phenological curve, which is the most likely vegetation-index
value for each day of the season, from a 2-D kernel density of (day of year, value).

- **Returns** a named numeric vector. It has 365, 46, 23, 24 or 12 values, depending on
  `frequency`, and the names are the days of the year (or of the growing season when `h = 2`).
  If the input has too few valid values, it returns `rep(NA, n)`, as npphen does.
- If `plot = TRUE`, it draws the curve.
- `frequency = "bi-weekly"` raises the same `nGS` error as npphen 2.0.1. This is deliberate.

```r
ref <- Phen(x = ndvi, dates = dates, h = 2, frequency = "16-days", rge = c(0, 10000), plot = FALSE)
```

### `PhenKplot(x, dates, h, xlab, ylab, rge, fast)`

Plots the density of vegetation-index values for each day of the season. The 50, 75, 90
and 95 % cumulative-density contours are drawn as filled bands, and the maximum-likelihood
curve as a dark red line. It is called for the plot. If the series has too few valid
values, it returns `rep(NA, 365)` without plotting.

```r
PhenKplot(ndvi, dates, h = 2, xlab = "DGS", ylab = "NDVI", rge = c(0, 10000))
```

### `ExtremeAnom(x, dates, h, refp, anop, rge, output = "both", rfd = 0.9, fast)`

Builds the reference phenology from the observations in `refp`. For each observation in
`anop`, it then computes:

- **anomaly**: the observation minus the reference curve value on the same day.
- **rfd**: the percentile (0–100) of the observation's position in the reference
  frequency distribution for that day. High values mark extreme anomalies.

`output` selects what is returned:

| `output` | Returns | Names |
|---|---|---|
| `"both"` | anomalies, then rfd values (length `2 * length(anop)`) | `anom_<date>`, `rfd_<date>` |
| `"anomalies"` | anomalies | `anom_<date>` |
| `"rfd"` | rfd percentiles | `rfd_<date>` |
| `"clean"` | anomalies where rfd ≥ `rfd * 100` (or rfd is NA); everything else `NA` | `<date>` |

```r
an <- ExtremeAnom(ndvi, dates, h = 2, refp = 1:423, anop = 424:929,
                  rge = c(0, 10000), output = "clean", rfd = 0.95)
```

## Rasters

The map functions apply the series functions to every cell of a multi-layer
`terra::SpatRaster`, with one layer per date. They read and write in blocks, so they
handle rasters larger than memory. They write the result to `outname` and return it as a
`SpatRaster`.

**Difference from npphen:** `nCluster` is the number of **threads**. npphen starts a
cluster of R processes instead. If you omit `nCluster`, all cores are used. Results do
not depend on the thread count.

### `PhenMap(s, dates, h, frequency = "16-days", nCluster, outname, datatype, rge, fast)`

Writes one layer per output day. The layer names are the days, as in `Phen`.

```r
library(terra)
s <- rast("ndvi_stack.tif")   # one layer per date
PhenMap(s, dates, h = 1, frequency = "16-days", nCluster = 8,
        outname = "phen.tif", datatype = "FLT4S", rge = c(0, 10000))
```

### `ExtremeAnoMap(s, dates, h, refp, anop, rge, output = "both", rfd = 0.9, nCluster, outname, datatype, fast)`

Writes the `ExtremeAnom` output for every cell. The layer names follow the table above.
With `output = "both"`, the file holds `2 * length(anop)` layers: all the anomaly layers
first, then all the rfd layers.

```r
ExtremeAnoMap(s, dates, h = 1, refp = 1:423, anop = 424:929, rge = c(0, 10000),
              output = "both", rfd = 0.9, nCluster = 8,
              outname = "anomalies.tif", datatype = "FLT4S")
```

## Internals exposed for validation

| Function | Equivalent |
|---|---|
| `npp_hpi(x)` | `ks::Hpi(x)` for an n × 2 matrix (day, value) with no NAs. Returns the 2 × 2 bandwidth matrix. |
| `npp_kde(x, H, rge, fast = FALSE, threads = 1)` | `ks::kde(x, H, xmin = c(1, rge[1]), xmax = c(365, rge[2]), gridsize = c(365, 500))$estimate`. Returns a 365 × 500 matrix. |

## Migrating from npphen

1. Replace `library(npphen)` with `library(npphenfast)`.
2. In the map functions, `nCluster` now sets the number of threads. Large values are
   cheap, so set it to the number of cores.
3. Nothing else changes. Code that handles npphen's errors and NA returns still works,
   because they are reproduced exactly.

The example data `phents` and `MegaDrought_spatRast.rda` ship with npphen, not with
npphenfast. Install npphen to use them:

```r
data(phents, package = "npphen")
s <- terra::unwrap(readRDS(system.file("extdata", "MegaDrought_spatRast.rda", package = "npphen")))
```
