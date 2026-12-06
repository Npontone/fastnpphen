// npphen_fast: a C++ port of the R package npphen 2.0.1 (Chavez, Estay, Lastra,
// Riquelme), including the parts of ks 1.15.x it depends on (ks::Hpi with the
// default SAMSE pilot, and ks::kde on a 365 x 500 grid).
//
// License: GPL (>= 3), as npphen and ks.
#pragma once
#include <cstdint>
#include <vector>

namespace npp {

constexpr int NDOY = 365;   // KDE grid rows (day of year / day of growing season)
constexpr int NVAL = 500;   // KDE grid columns (value axis)

// Error codes. Messages (identical to the R originals) are in error_message().
enum Err : int {
  OK = 0,
  E_RGE_LEN = 1,          // "rge must be a vector of length 2"
  E_RGE_ORDER = 2,        // "rge vector order must be minimum/maximum"
  E_LEN = 3,              // "N of dates and files do not match"
  E_FREQ = 4,             // "Invalid frequency. ..."
  E_H = 5,                // "Invalid h"
  E_IF_NA = 6,            // "missing value where TRUE/FALSE needed"
  E_NGS = 7,              // "object 'nGS' not found" (npphen::Phen bi-weekly bug)
  E_REF_ANO_LEN = 8,      // "Inconsistent anop or refp. ..."
  E_OUTPUT = 9,           // "Invalid output. ..."
  E_REF_ANO_ORDER = 10,   // "for refp or anop, lower value > upper value"
  E_RFD0 = 11,            // "For output = clean, rfd should be ..."
  E_ALL_NA = 12,          // PhenKplot: "Vector with only NA's. ..."
  E_RGE_X = 13,           // PhenKplot: "Inconsistency between rge and x. ..."
  E_CHOL = 14,            // "the leading minor of order k is not positive"
  E_REPL0 = 15,           // "replacement has length zero" (h = 2 with an NA date)
  E_OPTIM_INIT = 16,      // "initial value in 'vmmin' is not finite"
  E_OPTIM_FD = 17,        // "non-finite finite-difference value"
  E_INTERNAL = 99
};
const char* error_message(int code);

// Warning flags (OR-ed), mirroring warnings ks::kde emits in binned mode.
// W_EARLY_NA: the result is npphen's early return(rep(NA, ...)) (an unnamed logical
// vector in R), not a computed curve that happens to be NA.
enum Warn : int { W_GT_XMAX = 1, W_LT_XMIN = 2, W_EARLY_NA = 4 };

enum Freq : int { F_DAILY = 0, F_8DAY = 1, F_16DAY = 2, F_BIWEEKLY = 3, F_MONTHLY = 4 };
enum Output : int { O_BOTH = 0, O_ANOMALIES = 1, O_RFD = 2, O_CLEAN = 3 };

// Number of output values per frequency (365, 46, 23, 24, 12).
int freq_len(int freq);
// The DOY/DGS labels of the output values (1-based), length freq_len(freq).
const int* freq_days(int freq);

struct Options {
  // Kernel evaluation on the grid for the exact (n <= 500) KDE path.
  //   false: std::exp in every cell, as ks does.
  //   true (default):  exponential recurrence along the value axis (two multiplies per cell,
  //          relative error ~1e-14). Faster; same argmax except at exact ties.
  bool fast_exp = true;
  // Threads used inside one series (bandwidth pair sums, KDE grid, FFT).
  // Results do not depend on this number. 0 = all cores (capped at 16).
  int threads = 1;
};

// --- single series --------------------------------------------------------------
// x[n]: values (NaN = NA); doy[n]: lubridate::yday(dates) (NaN = NA date).
// Returns an Err code. out must hold freq_len(freq) doubles (NaN = NA).
// npphen_phen_bug: reproduce npphen::Phen's failure for frequency = "bi-weekly"
// on series that hit an early NA return (PhenMap's ff does not have this bug).
int phen(const double* x, const double* doy, int n, int h, int freq, double rge_lo,
         double rge_hi, double* out, int* warn, const Options& opt,
         bool npphen_phen_bug = true);

// ExtremeAnom. refp/anop are given by their min, max (1-based) and lengths.
// out must hold 2*(ano_max-ano_min+1) doubles; *out_len is set.
int extreme_anom(const double* x, const double* doy, int n, int h, int ref_min,
                 int ref_max, int ref_len, int ano_min, int ano_max, int ano_len,
                 double rge_lo, double rge_hi, int output, double rfd, double* out,
                 int* out_len, int* warn, const Options& opt);

// PhenKplot data: maxy[365] reference curve; cumdens[365*500] (column-major,
// DOY fastest, NaN = NA) the cumulative relative frequency surface that PhenKplot
// images. *na_result = 1 when PhenKplot would return rep(NA, 365) without plotting.
int phen_kplot(const double* x, const double* doy, int n, int h, double rge_lo,
               double rge_hi, double* maxy, double* cumdens, int* na_result,
               int* warn, const Options& opt);

// --- many series (PhenMap / ExtremeAnoMap) ---------------------------------------
// X is layer-major: X[t*ncell + i] is time step t of cell i (an R matrix from
// terra::values() passed as is, or a numpy (nt, rows, cols) array).
// Output is layer-major as well: out[k*ncell + i].
// On error, *err_cell is set to the 0-based cell that failed.
int phen_map(const double* X, int ncell, int nt, const double* doy, int h, int freq,
             double rge_lo, double rge_hi, int nthreads, double* out, int* err_cell,
             const Options& opt);

int extreme_ano_map(const double* X, int ncell, int nt, const double* doy, int h,
                    int ref_min, int ref_max, int ref_len, int ano_min, int ano_max,
                    int ano_len, double rge_lo, double rge_hi, int output, double rfd,
                    int nthreads, double* out, int* err_cell, const Options& opt);

// --- exposed internals (for testing against ks) -----------------------------------
// ks::Hpi(x) for a 2-column data set (no NAs). H is column-major 2x2.
int hpi(const double* x1, const double* x2, int n, double* H);
// ks::kde(x, H, xmin = c(1, lo), xmax = c(365, hi), gridsize = c(365, 500))$estimate,
// column-major 365 x 500.
int kde_grid(const double* x1, const double* x2, int n, const double* H, double lo,
             double hi, double* est, int* warn, const Options& opt);

}  // namespace npp
