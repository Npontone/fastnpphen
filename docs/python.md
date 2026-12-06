# npphen_fast: Python reference

`npphen_fast` exposes the same C++ engine as the R package through numpy. The
algorithms and outputs match npphen 2.0.1. The Python package does not plot and does
not read or write rasters: it takes and returns numpy arrays.

```python
import npphen_fast as nf
```

## Conventions

- **Missing values** are `NaN`, both in the input and in the output.
- **`dates`** can be numpy `datetime64`, `datetime.date` objects, or numbers. Numbers are
  taken as the day of year (1–366), the same value `lubridate::yday` gives.
- **`h`**: `1` = Northern Hemisphere, where the season starts on 1 January. `2` = Southern
  Hemisphere, where the season starts on 1 July.
- **`frequency`** is one of `nf.FREQUENCIES`: `"daily"`, `"8-days"`, `"16-days"`,
  `"bi-weekly"` or `"monthly"`.
- **`rge`** is `(min, max)`, the range of the vegetation index. Values outside it are
  dropped, and a `UserWarning` is issued, as in R.
- **`refp` and `anop`** are **1-based** index sequences, as in R. For example,
  `range(1, 424)` is R's `1:423`. Only their minimum, maximum and length are used, so
  pass contiguous ranges.
- **`threads`**: `0` uses all cores. Results do not depend on the thread count.
- **`fast`**: see the R docs. `True` uses the exponential recurrence (about 1e-14
  relative error) and `False` evaluates `exp` in every cell.
- **Errors** that npphen would raise with `stop()` come out as `nf.NpphenError`. Argument
  checks raise `ValueError`.

## Single series

### `phen(x, dates, h, frequency="16-days", rge=None, fast=True, threads=0)`

Returns the reference phenological curve as `(days, values)`. `days` is
`nf.select_dgs(frequency)`, and `values` has the same length. If npphen would return all
NA because there are too few valid observations, `values` is all `NaN`.

```python
days, ref = nf.phen(x, dates, h=2, frequency="16-days", rge=(0, 10000))
```

### `phen_kplot(x, dates, h, rge, fast=True, threads=0)`

Returns the data behind `PhenKplot` as `(maxy, cumdens)`, or `None` when npphen would
return NA.

- `maxy` has shape `(365,)` and holds the maximum-likelihood value for each day.
- `cumdens` has shape `(365, 500)` and holds the cumulative density. Its value axis is
  `np.linspace(rge[0], rge[1], 500)`.

To reproduce the R plot with matplotlib:

```python
import numpy as np, matplotlib.pyplot as plt
maxy, cum = nf.phen_kplot(x, dates, h=2, rge=(0, 10000))
days, vals = np.arange(1, 366), np.linspace(0, 10000, 500)
plt.contourf(days, vals, cum.T, levels=[0, 0.5, 0.75, 0.9, 0.95], cmap="hot", alpha=0.6)
plt.plot(days, maxy, color="darkred", lw=3)
```

### `extreme_anom(x, dates, h, refp, anop, rge, output="both", rfd=0.9, fast=True, threads=0)`

Returns a `dict`:

| `output` | Keys |
|---|---|
| `"both"` | `"anomalies"`, `"rfd"` |
| `"anomalies"` | `"anomalies"` |
| `"rfd"` | `"rfd"` |
| `"clean"` | `"clean"`: anomalies where rfd ≥ `rfd * 100` (or rfd is NaN); everything else `NaN` |

Each array has one value per index from `min(anop)` to `max(anop)`. Anomalies are the
observation minus the reference value. The rfd values are percentiles (0–100) in the
reference frequency distribution.

```python
res = nf.extreme_anom(x, dates, h=2, refp=range(1, 424), anop=range(424, 930),
                      rge=(0, 10000))
anom, rfd = res["anomalies"], res["rfd"]
```

## Arrays of series (maps)

These functions take an array `X` of shape `(time, ...)`, for example
`(time, rows, cols)`. They process every series in parallel, one per thread.

### `phen_map(X, dates, h, frequency="16-days", rge=None, threads=0, fast=True)`

Returns `(days, out)`, where `out` has shape `(len(days), ...)`.

### `extreme_ano_map(X, dates, h, refp, anop, rge, output="both", rfd=0.9, threads=0, fast=True)`

Returns `out` with shape `(n_layers, ...)`. `n_layers` is `len(anop range)`, or twice
that for `output="both"`, in which case all the anomaly layers come first and then all
the rfd layers.

If a cell raises an npphen error, the call raises `NpphenError("cell <i>: ...")`, where
`i` is the 0-based index of the flattened cell.

### Example with rasterio

```python
import numpy as np, rasterio
import npphen_fast as nf

with rasterio.open("ndvi_stack.tif") as src:         # one band per date
    cube = src.read().astype("float64")              # (time, rows, cols)
    cube[cube == src.nodata] = np.nan
    profile = src.profile

days, phen = nf.phen_map(cube, dates, h=1, frequency="16-days", rge=(0, 10000))

profile.update(count=phen.shape[0], dtype="float32", nodata=np.nan)
with rasterio.open("phen.tif", "w", **profile) as dst:
    dst.write(phen.astype("float32"))
    dst.descriptions = tuple(str(d) for d in days)
```

Unlike R's `PhenMap`, `phen_map` keeps the whole cube in memory. For very large rasters,
read and process them in row blocks.

## Helpers and internals

| Name | Description |
|---|---|
| `FREQUENCIES` | The valid `frequency` strings. |
| `select_dgs(frequency)` | The output days for a frequency, the same values as npphen's `select_DGS`. |
| `NpphenError` | Raised for npphen-level errors. |
| `hpi(x)` | `ks::Hpi` for an `(n, 2)` array of (day, value) with no NaN. Returns a 2 × 2 matrix. |
| `kde(x, H, rge, fast=False, threads=1)` | `ks::kde(..., gridsize = c(365, 500))$estimate`. Returns a `(365, 500)` array. |
