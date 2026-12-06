// C ABI for npphen_fast. Every function takes only pointers, so the DLL can be
// called from R via .C() (no Rtools needed) and from Python via ctypes.
// GPL (>= 3).
#include <cstring>

#include "npphen_core.hpp"

#ifdef _WIN32
#define NPP_EXPORT extern "C" __declspec(dllexport)
#else
#define NPP_EXPORT extern "C" __attribute__((visibility("default")))
#endif

// fast: exp recurrence on (1, default) or std::exp per cell (0).
// threads: threads inside one series (0 = all cores, capped at 16).
static npp::Options opts(const int* fast, const int* threads = nullptr) {
  npp::Options o;
  o.fast_exp = fast && *fast;
  o.threads = threads ? *threads : 1;
  return o;
}

// rge: c(lo, hi). phen_bug: reproduce npphen::Phen's bi-weekly early-return error.
NPP_EXPORT void npp_phen(double* x, double* doy, int* n, int* h, int* freq, double* rge,
                         int* phen_bug, int* fast, int* threads, double* out, int* status,
                         int* warn) {
  *warn = 0;
  *status = npp::phen(x, doy, *n, *h, *freq, rge[0], rge[1], out, warn, opts(fast, threads),
                      *phen_bug != 0);
}

// refp, anop: c(min, max, length) of the index vectors (1-based)
NPP_EXPORT void npp_extreme_anom(double* x, double* doy, int* n, int* h, int* refp, int* anop,
                                 double* rge, int* output, double* rfd, int* fast, int* threads,
                                 double* out, int* out_len, int* status, int* warn) {
  *warn = 0;
  *status = npp::extreme_anom(x, doy, *n, *h, refp[0], refp[1], refp[2], anop[0], anop[1],
                              anop[2], rge[0], rge[1], *output, *rfd, out, out_len, warn,
                              opts(fast, threads));
}

NPP_EXPORT void npp_phen_kplot(double* x, double* doy, int* n, int* h, double* rge, int* fast,
                               int* threads, double* maxy, double* cumdens, int* na_result, int* status,
                               int* warn) {
  *warn = 0;
  *status = npp::phen_kplot(x, doy, *n, *h, rge[0], rge[1], maxy, cumdens, na_result, warn,
                            opts(fast, threads));
}

NPP_EXPORT void npp_phen_map(double* X, int* ncell, int* nt, double* doy, int* h, int* freq,
                             double* rge, int* nthreads, int* fast, double* out, int* status,
                             int* err_cell) {
  *status = npp::phen_map(X, *ncell, *nt, doy, *h, *freq, rge[0], rge[1], *nthreads, out,
                          err_cell, opts(fast));
}

NPP_EXPORT void npp_extreme_ano_map(double* X, int* ncell, int* nt, double* doy, int* h,
                                    int* refp, int* anop, double* rge, int* output,
                                    double* rfd, int* nthreads, int* fast, double* out,
                                    int* status, int* err_cell) {
  *status = npp::extreme_ano_map(X, *ncell, *nt, doy, *h, refp[0], refp[1], refp[2], anop[0],
                                 anop[1], anop[2], rge[0], rge[1], *output, *rfd, *nthreads,
                                 out, err_cell, opts(fast));
}

NPP_EXPORT void npp_hpi(double* x1, double* x2, int* n, double* H, int* status) {
  *status = npp::hpi(x1, x2, *n, H);
}

NPP_EXPORT void npp_kde(double* x1, double* x2, int* n, double* H, double* rge, int* fast,
                        int* threads, double* est, int* status, int* warn) {
  *warn = 0;
  *status = npp::kde_grid(x1, x2, *n, H, rge[0], rge[1], est, warn, opts(fast, threads));
}

// For ctypes: pointer to a static message string.
NPP_EXPORT const char* npp_errmsg(int code) { return npp::error_message(code); }

// For .C(): writes the message into the caller's buffer msg[0] (>= 256 chars).
NPP_EXPORT void npp_errmsg_R(int* code, char** msg) {
  std::strncpy(msg[0], npp::error_message(*code), 255);
  msg[0][255] = '\0';
}
