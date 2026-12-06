# fastnpphen

A C++ port of the R package [**npphen 2.0.1**](https://CRAN.R-project.org/package=npphen)
(Chávez, Estay, Lastra and Riquelme), which estimates vegetation phenology and anomalies
from remote-sensing time series. It also ports the parts of [**ks 1.15**](https://CRAN.R-project.org/package=ks)
that npphen depends on: `ks::Hpi` with the SAMSE pilot, and `ks::kde`, both binned and
exact, on npphen's 365 × 500 grid.

It gives the same results as npphen and runs about **70–220× faster** on single series
and about **100× faster** on rasters.

The repository holds two packages built on one DLL:

| Package | Language | What it is |
|---|---|---|
| [`npphenfast`](R/npphenfast) | R | Drop-in replacement for npphen: `Phen`, `PhenKplot`, `PhenMap`, `ExtremeAnom`, `ExtremeAnoMap`. They take the same arguments and return the same values, names, errors, warnings and plots. |
| [`npphen_fast`](python) | Python | A numpy API over the same DLL. |

> **Platform:** the prebuilt DLL is for **Windows x64** and needs a CPU with **AVX2**
> (most CPUs from 2013 onward). Other platforms need a build from source, and the
> wrappers currently look for a `.dll`. See [Building from source](#building-from-source).

---

## Installation

### R

You need R ≥ 4.0 on Windows. The DLL is prebuilt, so you do **not** need Rtools.

```r
install.packages(c("remotes", "terra", "lubridate"))
remotes::install_github("Npontone/fastnpphen", subdir = "R/npphenfast")
```

Or install from a local clone:

```
git clone https://github.com/Npontone/fastnpphen.git
R CMD INSTALL fastnpphen/R/npphenfast
```

Check that it works:

```r
library(npphenfast)
set.seed(1)
dates <- seq(as.Date("2001-01-01"), by = "16 days", length.out = 400)
x <- 4000 + 2500 * sin(2 * pi * (as.numeric(format(dates, "%j")) - 30) / 365) + rnorm(400, 0, 300)
Phen(x, dates, h = 1, frequency = "16-days", rge = c(0, 10000))
```

### Python

You need Python ≥ 3.8 and numpy on Windows.

```
pip install "git+https://github.com/Npontone/fastnpphen.git#subdirectory=python"
```

Or from a local clone: `pip install ./fastnpphen/python`.

```python
import npphen_fast as nf
print(nf.FREQUENCIES)
```

---

## Quick start

### R: replace `library(npphen)`

Existing npphen code runs unchanged after you swap the `library()` call:

```r
library(npphenfast)            # instead of library(npphen)
library(terra)

# One series: reference phenology curve (Southern Hemisphere, MODIS 16-day NDVI)
ref <- Phen(x = ndvi, dates = dates, h = 2, frequency = "16-days", rge = c(0, 10000))

# Anomalies in the last part of the record, against the first part as the reference
an <- ExtremeAnom(x = ndvi, dates = dates, h = 2, refp = 1:423, anop = 424:929,
                  rge = c(0, 10000), output = "both", rfd = 0.9)

# Rasters: nCluster is the number of threads (default: all cores)
PhenMap(s = stack, dates = dates, h = 1, frequency = "16-days", nCluster = 8,
        outname = "phen.tif", datatype = "FLT4S", rge = c(0, 10000))
ExtremeAnoMap(s = stack, dates = dates, h = 1, refp = 1:423, anop = 424:929,
              rge = c(0, 10000), output = "clean", rfd = 0.9, nCluster = 8,
              outname = "anom.tif", datatype = "FLT4S")
```

If you load both packages, load `npphenfast` second, or call its functions as
`npphenfast::Phen(...)`, because the two packages use the same function names.

### Python

```python
import numpy as np
import npphen_fast as nf

# x: 1-D array (NaN = missing); dates: datetime64 / datetime.date, or day-of-year numbers
days, ref = nf.phen(x, dates, h=2, frequency="16-days", rge=(0, 10000))

res = nf.extreme_anom(x, dates, h=2, refp=range(1, 424), anop=range(424, 930),
                      rge=(0, 10000))           # refp/anop are 1-based, as in R
res["anomalies"], res["rfd"]

# cube: array of shape (time, rows, cols)
days, phen_cube = nf.phen_map(cube, dates, h=1, frequency="16-days", rge=(0, 10000))
anom_cube = nf.extreme_ano_map(cube, dates, h=1, refp=range(1, 424),
                               anop=range(424, 930), rge=(0, 10000), output="clean")
```

Full references: **[docs/R.md](docs/R.md)** and **[docs/python.md](docs/python.md)**.

---

## Speed

Windows, R 4.5.2, a single call each, `threads = 0`:

| Series                          | n   | npphen `Phen` | npphenfast | × | npphen `ExtremeAnom` | npphenfast | × |
|---------------------------------|-----|------:|------:|----:|------:|------:|----:|
| MODIS 8-day (`phents`, binned)  | 929 | 1947 ms | 15.8 ms | 123 | 2853 ms | 20.5 ms | 139 |
| 16-day, exact KDE               | 404 | 1037 ms | 4.8 ms  | 216 | 1547 ms | 8.3 ms  | 186 |
| 8-day, binned KDE               | 622 | 1677 ms | 14.2 ms | 118 | 1863 ms | 8.4 ms  | 222 |
| daily, one gappy season         | 278 |  297 ms | 4.2 ms  |  71 |  387 ms | 4.3 ms  |  90 |
| short, sparse                   |  68 |  307 ms | 3.3 ms  |  93 |  967 ms | 6.5 ms  | 149 |

Rasters (the 8 × 8 × 929 `MegaDrought` example, 2 cores in both packages):
`PhenMap` dropped from 102 s to 1.1 s and `ExtremeAnoMap` from 88 s to 0.6 s. The map
functions run one series per thread, so they scale with the number of cores.

The speed-up comes from these changes:

- The binned `Hpi` pair sums are computed as a separable sparse convolution.
- The binned KDE uses real FFTs (pocketfft) on padded, pruned grids.
- The exact KDE uses an exponential recurrence along the value axis.
- The cumulative-density lookup sorts only the values it needs.
- All of these run multithreaded within a single series.

---

## Fidelity

The port was tested against npphen 2.0.1 and ks 1.15.3. The test scripts are in [`tests/`](tests).

- **`tests/compare_npphen.R`** runs 120 synthetic and real series. They cover h = 1
  and 2, every frequency, n ≤ 500 and n > 500, NAs, values outside `rge`, short gappy
  daily seasons, and both `Phen` and `ExtremeAnom` (outputs "both" and "clean"). All
  360 calls return a result `identical()` to npphen's, and the error cases raise the
  same errors.
- **`tests/test_maps.R`** checks the `PhenMap` and `ExtremeAnoMap` rasters. Their values,
  NA pattern and layer names are identical to npphen's.
- **`tests/test_ks.R`** checks the ks ports. `Hpi` agrees with ks to about 1e-13
  relative error and `kde` to about 1e-15.

npphen's quirks are reproduced on purpose, so results and failures match:

- the `nGS` error in `Phen(frequency = "bi-weekly")`
- `if()` conditions that are sensitive to NA
- NA counted as a value in the uniqueness check
- ks's SAMSE pilot indexing
- the `symconv` half-cell shift
- `as.character` (15-digit) matching in the RFD lookup

Floating-point output is not bit-identical to R. R's mingw libm and MSVC's
`exp`/`log`/`pow` differ in the last bit for some inputs. The guarantee covers the
discrete outputs: the argmax value per day, the RFD percentiles and the NA pattern.
These can differ only at exact floating-point ties in the density, and no such tie
occurred in the tests.

`fast = TRUE` (the default) uses the exponential recurrence on the exact-KDE path,
which has about 1e-14 relative error in the density. `fast = FALSE` evaluates `exp` in
every cell, as ks does. Both settings gave identical npphen outputs on the full test
suite. Results do not depend on the number of threads.

---

## Building from source

The prebuilt DLLs are committed at `R/npphenfast/inst/libs/x64/npphenfast.dll` and
`python/npphen_fast/npphenfast.dll`. Rebuild them if you change the C++ code or need a
build without AVX2.

You need **Visual Studio 2022** (or Build Tools) with the C++ workload. From a Windows
command prompt, run:

```
build.bat
```

The script compiles `src/npphen_core.cpp` and `src/capi.cpp` with `/O2 /arch:AVX2` into
`build\npphenfast.dll` and copies the DLL into the R and Python packages. Then reinstall
them:

```
R CMD INSTALL R\npphenfast
pip install .\python
```

For CPUs without AVX2, remove `/arch:AVX2` from `build.bat`.

The C++ code is standard C++17. Its only dependency is the header-only pocketfft in
`third_party/`, so it should also compile on Linux and macOS (for example with
`g++ -O2 -std=c++17 -shared -fPIC src/*.cpp -o npphenfast.so -pthread`), but this has
not been tested. The wrappers would also need changes. The R package needs a `src/`
build or a renamed library. The Python loader in `python/npphen_fast/__init__.py` would
have to load the `.so` or `.dylib` file instead of `npphenfast.dll`. Pull requests are
welcome.

### Layout

```
src/            C++ core (npphen_core.cpp/.hpp) and the C API (capi.cpp)
third_party/    pocketfft (header-only FFT, BSD-3)
R/npphenfast/   R package (R wrappers, prebuilt DLL)
python/         Python package npphen_fast (ctypes wrapper, prebuilt DLL)
tests/          validation and benchmark scripts against npphen / ks
docs/           function references for R and Python
build.bat       MSVC build script
```

### Running the tests

The R tests need npphen and ks installed alongside npphenfast:

```
cd tests
Rscript compare_npphen.R      # 120 series × (Phen, ExtremeAnom both/clean) vs npphen
Rscript test_maps.R           # PhenMap / ExtremeAnoMap rasters vs npphen
Rscript test_ks.R             # Hpi / kde vs ks
python  test_python.py        # Python bindings smoke test
```

The R scripts prepend the default Windows user library
(`%LOCALAPPDATA%/R/win-library/4.5`) to `.libPaths()`. Edit that line if your packages
are installed elsewhere.

---

## Citation

If you use this package, please cite the original npphen paper:

> Chávez, R.O., Estay, S.A., Lastra, J.A., Riquelme, C.G., Olea, M., Aguayo, J.,
> Decuyper, M. (2023). npphen: An R-Package for Detecting and Mapping Extreme Vegetation
> Anomalies Based on Remotely Sensed Phenological Variability. *Remote Sensing*, 15(1), 73.
> https://doi.org/10.3390/rs15010073

Please also mention that you used the `fastnpphen` C++ port
(https://github.com/Npontone/fastnpphen).

## License

GPL (≥ 3), the same license as npphen and ks; see [LICENSE](LICENSE).
`third_party/pocketfft_hdronly.h` is BSD-3-Clause; see
[its license file](third_party/POCKETFFT_LICENSE.md).

This is an independent port. It is not affiliated with or endorsed by the npphen authors.
