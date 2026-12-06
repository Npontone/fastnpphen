// npphen_fast core. See npphen_core.hpp. GPL (>= 3).
//
// The structure follows the R sources line by line (npphen 2.0.1; ks 1.15.x:
// Hpi, psifun2, gsamse, kfe, dmvnorm.deriv.sum, binning, kdde.binned.nd,
// symconv.nd, kde.grid.2d; stats::optim BFGS = vmmin + numerical gradient;
// R's reference LAPACK for 2x2 chol / chol2inv / det). Comments name the R
// expression each block reproduces. Where R uses long double accumulators
// (sum, cumsum, colSums, var) a compensated sum is used instead.
#include "npphen_core.hpp"

#define POCKETFFT_NO_MULTITHREADING
#define POCKETFFT_CACHE_SIZE 32
#include "../third_party/pocketfft_hdronly.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <thread>
#include <vector>

namespace npp {

const char* error_message(int code) {
  switch (code) {
    case OK: return "";
    case E_RGE_LEN: return "rge must be a vector of length 2";
    case E_RGE_ORDER: return "rge vector order must be minimum/maximum";
    case E_LEN: return "N of dates and files do not match";
    case E_FREQ: return "Invalid frequency. Must be one of: daily, 8-days, 16-days, bi-weekly or monthly";
    case E_H: return "Invalid h";
    case E_IF_NA: return "missing value where TRUE/FALSE needed";
    case E_NGS: return "object 'nGS' not found";
    case E_REF_ANO_LEN: return "Inconsistent anop or refp. Arguments refp and anop can't be grater than length(x)";
    case E_OUTPUT: return "Invalid output. Must be 'both', 'anomalies', 'rfd' or 'clean'";
    case E_REF_ANO_ORDER: return "for refp or anop, lower value > upper value";
    case E_RFD0: return "For output = clean, rfd should be a value between 0 - 0.99";
    case E_ALL_NA: return "Vector with only NA's. Please check your input data";
    case E_RGE_X: return "Inconsistency between rge and x. Please check your input data";
    case E_CHOL: return "the leading minor is not positive (chol failed)";
    case E_REPL0: return "replacement has length zero";
    case E_OPTIM_INIT: return "initial value in 'vmmin' is not finite";
    case E_OPTIM_FD: return "non-finite finite-difference value";
    default: return "internal error";
  }
}

namespace {

const double NA = std::numeric_limits<double>::quiet_NaN();
const double LOG2PI = std::log(2.0 * 3.14159265358979323846);
const double PI_INV = 1.0 / 3.14159265358979323846;  // R: pi^(-1)

struct Fail {
  int code;
};
[[noreturn]] void fail(int c) { throw Fail{c}; }

inline bool isna(double v) { return std::isnan(v); }

// Compensated (Neumaier) accumulator, standing in for R's LDOUBLE sums.
struct Acc {
  double s = 0.0, c = 0.0;
  inline void add(double x) {
    double t = s + x;
    if (std::fabs(s) >= std::fabs(x))
      c += (s - t) + x;
    else
      c += (x - t) + s;
    s = t;
  }
  inline double val() const { return s + c; }
};

int resolve_threads(int t) {
  if (t <= 0) t = static_cast<int>(std::min(16u, std::max(1u, std::thread::hardware_concurrency())));
  return std::max(1, t);
}

// Run fn(chunk) for chunk = 0..nchunks-1 on up to nthreads threads. Callers make
// the work per chunk independent of the thread count, so results are too.
template <class F>
void parallel_chunks(int nchunks, int nthreads, F fn) {
  nthreads = std::min(resolve_threads(nthreads), nchunks);
  if (nthreads <= 1) {
    for (int c = 0; c < nchunks; ++c) fn(c);
    return;
  }
  std::atomic<int> next{0};
  std::exception_ptr err;
  std::atomic<bool> failed{false};
  auto worker = [&]() {
    try {
      for (int c; !failed.load() && (c = next.fetch_add(1)) < nchunks;) fn(c);
    } catch (...) {
      if (!failed.exchange(true)) err = std::current_exception();
    }
  };
  std::vector<std::thread> pool;
  for (int t = 1; t < nthreads; ++t) pool.emplace_back(worker);
  worker();
  for (auto& th : pool) th.join();
  if (err) std::rethrow_exception(err);
}

// seq(from, to, length.out = len) exactly as seq.default computes it.
void seq_len_out(double from, double to, int len, double* out) {
  if (len == 1) { out[0] = from; return; }
  if (len == 2) { out[0] = from; out[1] = to; return; }
  if (from == to) { for (int k = 0; k < len; ++k) out[k] = from; return; }
  const int n1 = len - 1;
  const double by = (to - from) / n1;
  out[0] = from;
  for (int k = 1; k <= len - 2; ++k) out[k] = from + k * by;
  out[len - 1] = to;
}

// ---------------------------------------------------------------------------
// 2x2 linear algebra, reproducing R's reference BLAS/LAPACK operation order
// ---------------------------------------------------------------------------
struct M2 {
  double m11, m21, m12, m22;  // column-major
};

// A %*% B via reference dgemm: C(i,j) = B(1,j)*A(i,1) + B(2,j)*A(i,2)
inline M2 mul(const M2& A, const M2& B) {
  M2 C;
  C.m11 = B.m11 * A.m11 + B.m21 * A.m12;
  C.m21 = B.m11 * A.m21 + B.m21 * A.m22;
  C.m12 = B.m12 * A.m11 + B.m22 * A.m12;
  C.m22 = B.m12 * A.m21 + B.m22 * A.m22;
  return C;
}

struct Chol {
  double u11, u12, u22;
};

// base::chol (dpotrf2 on 2x2, upper triangle)
inline bool chol2_try(const M2& A, Chol& U) {
  if (!(A.m11 > 0)) return false;
  U.u11 = std::sqrt(A.m11);
  U.u12 = A.m12 / U.u11;
  double t = -(U.u12 * U.u12) + A.m22;
  if (!(t > 0)) return false;
  U.u22 = std::sqrt(t);
  return true;
}
inline Chol chol2(const M2& A) {
  Chol U;
  if (!chol2_try(A, U)) fail(E_CHOL);
  return U;
}

// chol2inv: dtrti2 + dlauu2
inline M2 chol2inv(const Chol& U) {
  double i11 = 1.0 / U.u11;
  double i22 = 1.0 / U.u22;
  double i12 = (U.u12 != 0.0) ? (-i22) * (U.u12 * i11) : (-i22) * U.u12;
  M2 R;
  R.m11 = i11 * i11 + i12 * i12;
  R.m12 = R.m21 = i12 * i22;
  R.m22 = i22 * i22;
  return R;
}

// det(): dgetrf2 + sign * exp(sum(log|u_ii|))
inline double det2(const M2& A) {
  double a11 = A.m11, a21 = A.m21, a12 = A.m12, a22 = A.m22;
  int sign = 1;
  if (std::fabs(a21) > std::fabs(a11)) {
    std::swap(a11, a21);
    std::swap(a12, a22);
    sign = -sign;
  }
  if (a11 == 0.0) return 0.0;
  double l21 = a21 * (1.0 / a11);
  double u22 = a22 + (-a12) * l21;
  if (u22 == 0.0) return 0.0;
  double mod = std::log(std::fabs(a11)) + std::log(std::fabs(u22));
  if (a11 < 0) sign = -sign;
  if (u22 < 0) sign = -sign;
  return sign * std::exp(mod);
}

// accurate a*d - b*c
inline double det_acc(double a, double d, double b, double c) {
  double p = a * d, q = b * c;
  double ep = std::fma(a, d, -p), eq = std::fma(b, c, -q);
  return (p - q) + (ep - eq);
}

// Eigen-decomposition of a symmetric 2x2: lambda1 >= lambda2, unit v1 (v2 = perp).
inline void eig_sym(const M2& A, double& l1, double& l2, double& v1x, double& v1y) {
  const double a = A.m11, b = A.m21, c = A.m22;
  if (b == 0.0) {
    if (a >= c) { l1 = a; l2 = c; v1x = 1; v1y = 0; }
    else { l1 = c; l2 = a; v1x = 0; v1y = 1; }
    return;
  }
  const double ht = 0.5 * (a + c), hd = 0.5 * (a - c);
  const double r = std::hypot(hd, b);
  l1 = ht + r;
  const double det = det_acc(a, c, b, b);
  l2 = (l1 != 0.0) ? det / l1 : ht - r;
  if (ht < 0) {  // both large negative: compute l2 directly, l1 by det
    l2 = ht - r;
    l1 = (l2 != 0.0) ? det / l2 : ht + r;
  }
  double x, y;
  if (hd >= 0) { x = hd + r; y = b; }
  else { x = b; y = r - hd; }
  const double nr = std::hypot(x, y);
  v1x = x / nr;
  v1y = y / nr;
}

// ks::matrix.sqrt (u %*% diag(sqrt(d)) %*% t(v)) for a symmetric matrix.
inline M2 sqrtm_sym(const M2& A) {
  double l1, l2, vx, vy;
  eig_sym(A, l1, l2, vx, vy);
  const double s1 = (l1 < 0 ? -1.0 : 1.0) * std::sqrt(std::fabs(l1));
  const double s2 = (l2 < 0 ? -1.0 : 1.0) * std::sqrt(std::fabs(l2));
  const double wx = -vy, wy = vx;
  M2 R;
  R.m11 = s1 * vx * vx + s2 * wx * wx;
  R.m21 = R.m12 = s1 * vx * vy + s2 * wx * wy;
  R.m22 = s1 * vy * vy + s2 * wy * wy;
  return R;
}

// max(sqrt(abs(svd(H)$d))) for symmetric H
inline double lambda_max(const M2& H) {
  double l1, l2, vx, vy;
  eig_sym(H, l1, l2, vx, vy);
  return std::sqrt(std::max(std::fabs(l1), std::fabs(l2)));
}

// var(cbind(x1, x2)): two-pass mean, then cross-products / (n - 1)
M2 var2(const double* x1, const double* x2, int n) {
  auto mean = [n](const double* x) {
    Acc s;
    for (int i = 0; i < n; ++i) s.add(x[i]);
    const double m = s.val() / n;
    Acc t;
    for (int i = 0; i < n; ++i) t.add(x[i] - m);
    return m + t.val() / n;
  };
  const double m1 = mean(x1), m2 = mean(x2);
  Acc s11, s12, s22;
  for (int i = 0; i < n; ++i) {
    const double d1 = x1[i] - m1, d2 = x2[i] - m2;
    double p = d1 * d1; s11.add(p); s11.add(std::fma(d1, d1, -p));
    p = d1 * d2; s12.add(p); s12.add(std::fma(d1, d2, -p));
    p = d2 * d2; s22.add(p); s22.add(std::fma(d2, d2, -p));
  }
  const double n1 = n - 1;
  M2 V;
  V.m11 = s11.val() / n1;
  V.m21 = V.m12 = s12.val() / n1;
  V.m22 = s22.val() / n1;
  return V;
}

// ---------------------------------------------------------------------------
// Gaussian density derivatives (ks::dmvnorm.deriv.unique recursion, d = 2)
// ---------------------------------------------------------------------------
// H_(a,b) for all a+b = r (index b), the polynomial factor of the r-th order
// derivative, built with ks' recursion: an index of order i is reached from
// (old + e1) for all old, or (0, i-1) + e2.
inline void hermite2(int r, double arg1, double arg2, double G11, double G12, double G22,
                     double* out) {
  double h0[16], h1[16], hn[16];
  if (r == 0) { out[0] = 1.0; return; }
  h0[0] = 1.0;
  h1[0] = arg1;
  h1[1] = arg2;
  if (r == 1) { out[0] = h1[0]; out[1] = h1[1]; return; }
  for (int i = 2; i <= r; ++i) {
    for (int b = 0; b <= i - 1; ++b) {
      const int olda = i - 1 - b;
      double v = arg1 * h1[b];
      if (olda >= 1) v = v - (G11 * olda) * h0[b];
      if (b >= 1) v = v - (G12 * b) * h0[b - 1];
      hn[b] = v;
    }
    {
      double v = arg2 * h1[i - 1];
      if (i - 1 >= 1) v = v - (G22 * (i - 1)) * h0[i - 2];
      hn[i] = v;
    }
    for (int b = 0; b <= i - 1; ++b) h0[b] = h1[b];
    for (int b = 0; b <= i; ++b) h1[b] = hn[b];
  }
  for (int b = 0; b <= r; ++b) out[b] = h1[b];
}

inline int popcount(unsigned v) {
  int c = 0;
  while (v) { c += v & 1u; v >>= 1; }
  return c;
}

// psins(r = c(a, b), Sigma): r-th derivative of N(0, 2 Sigma) at 0
double psins(int a, int b, const M2& Sigma) {
  M2 S2{2 * Sigma.m11, 2 * Sigma.m21, 2 * Sigma.m12, 2 * Sigma.m22};
  const Chol U = chol2(S2);
  const M2 Gi = chol2inv(U);
  const double dens = std::exp((-(std::log(U.u11) + std::log(U.u22))) - LOG2PI);
  const int r = a + b;
  double H[16];
  hermite2(r, 0.0, 0.0, Gi.m11, Gi.m12, Gi.m22, H);
  const double sgn = (r % 2) ? -1.0 : 1.0;
  return dens * (H[b] * sgn);
}

// derivative of N(0, I) at 0, minimal index (r-b, b)
double kzero_I(int r, int b) {
  const double dens = std::exp(-(0.0) - LOG2PI);
  double H[16];
  hermite2(r, 0.0, 0.0, 1.0, -0.0, 1.0, H);
  const double sgn = (r % 2) ? -1.0 : 1.0;
  return dens * (H[b] * sgn);
}

// ks::gsamse. psihat6: the full 64-vector from kfe (nstage = 2 only).
double gsamse(const M2& Sstar, int n, int modr, int nstage, const double* psihat6) {
  const int d = 2;
  std::vector<double> K, psi;
  for (int b = 0; b <= modr; ++b) {
    const int a = modr - b;
    if (a % 2 || b % 2) continue;  // is.even
    K.push_back(kzero_I(modr, b));
    double A3 = 0.0;
    if (modr == 6) {
      A3 = A3 + psins(a + 2, b, Sstar);
      A3 = A3 + psins(a, b + 2, Sstar);
    } else if (modr == 4) {
      if (nstage == 1) {
        A3 = A3 + psins(a + 2, b, Sstar);
        A3 = A3 + psins(a, b + 2, Sstar);
      } else {
        // psihat[which.mat(r + 2*elem(j, d), derivt6)]: the position m (1-based) in
        // the minimal order-6 index list indexes the FULL 64-vector. Reproduced.
        const int m1 = b + 1;       // (a+2, b) is at minimal position b+1
        const int m2 = b + 2 + 1;   // (a, b+2) at position b+3
        A3 = A3 + psihat6[m1 - 1];
        A3 = A3 + psihat6[m2 - 1];
      }
    }
    psi.push_back(A3);
  }
  Acc A1, A2, A3;
  for (size_t i = 0; i < K.size(); ++i) {
    A1.add(K[i] * K[i]);
    A2.add(K[i] * psi[i]);
    A3.add(psi[i] * psi[i]);
  }
  const double B1 = (2.0 * modr + 2 * d) * A1.val();
  const double B2 = (modr + d - 2.0) * A2.val();
  const double B3 = A3.val();
  const double gamma1 = (-B2 + std::sqrt(B2 * B2 + 4 * B1 * B3)) / (2 * B1);
  return std::pow(gamma1 * n, -1.0 / (modr + d + 2));
}

// ---------------------------------------------------------------------------
// ks::kfe(x, G = g^2 I, deriv.order = r): psi (full 2^r vector, deriv.vec order)
// ---------------------------------------------------------------------------
void kfe_unbinned(const double* x1, const double* x2, int n, double g, int r,
                  double* psi_full, int nthreads) {
  const double g2 = g * g;
  const M2 G{g2, 0.0, 0.0, g2};
  const Chol U = chol2(G);
  const M2 Gi = chol2inv(U);
  const double cst = (-(std::log(U.u11) + std::log(U.u22))) - LOG2PI;
  // G is g^2 I: Gi[1,2] is a signed zero, so ks' recursion reduces exactly to
  // H(0,b) = arg2 H(0,b-1) - (G22 (b-1)) H(0,b-2) and
  // H(a,b) = arg1 H(a-1,b) - (G11 (a-1)) H(a-2,b)  (same operations, same order).
  const double G11 = Gi.m11, G22 = Gi.m22;
  double c1[16], c2[16];
  for (int k = 0; k <= r; ++k) { c1[k] = G11 * (k - 1); c2[k] = G22 * (k - 1); }
  const double iu11 = U.u11, iu22 = U.u22;
  // pairs (i < j), ordered by j then i; difs = x[i] - x[j]. Chunks over j with
  // equal pair counts; partial sums combined in chunk order.
  const int NCH = std::max(1, std::min(64, n / 8));
  std::vector<int> jb(NCH + 1);
  for (int k = 0; k <= NCH; ++k)
    jb[k] = std::min(n, static_cast<int>(std::ceil(n * std::sqrt(static_cast<double>(k) / NCH))));
  jb[0] = 1;
  jb[NCH] = n;
  std::vector<Acc> part(static_cast<size_t>(NCH) * (r + 1));
  parallel_chunks(NCH, nthreads, [&](int ch) {
    std::vector<double> a1(n), a2(n), ph(n);
    Acc* acc = &part[static_cast<size_t>(ch) * (r + 1)];
    for (int j = std::max(1, jb[ch]); j < jb[ch + 1]; ++j) {
      const double xj1 = x1[j], xj2 = x2[j];
      for (int i = 0; i < j; ++i) {
        const double d1 = x1[i] - xj1, d2 = x2[i] - xj2;
        a1[i] = G11 * d1;
        a2[i] = G22 * d2;
        const double z1 = d1 / iu11, z2 = d2 / iu22;
        ph[i] = cst - 0.5 * (z1 * z1 + z2 * z2);
      }
      for (int i = 0; i < j; ++i) ph[i] = std::exp(ph[i]);
      double s[16] = {0};
      for (int i = 0; i < j; ++i) {
        const double phi = ph[i];
        if (phi == 0.0) continue;
        const double A1 = a1[i], A2 = a2[i];
        double Q[16];
        Q[0] = 1.0;
        Q[1] = A2;
        for (int k = 2; k <= r; ++k) Q[k] = A2 * Q[k - 1] - c2[k] * Q[k - 2];
        for (int b = 0; b <= r; ++b) {
          const int a = r - b;
          double hm2 = Q[b], hm1 = A1 * Q[b];
          double h = (a == 0) ? hm2 : hm1;
          for (int k = 2; k <= a; ++k) {
            h = A1 * hm1 - c1[k] * hm2;
            hm2 = hm1;
            hm1 = h;
          }
          s[b] += phi * h;
        }
      }
      for (int b = 0; b <= r; ++b) acc[b].add(s[b]);
    }
  });
  std::vector<Acc> acc(r + 1);
  for (int ch = 0; ch < NCH; ++ch)
    for (int b = 0; b <= r; ++b) {
      acc[b].add(part[static_cast<size_t>(ch) * (r + 1) + b].s);
      acc[b].add(part[static_cast<size_t>(ch) * (r + 1) + b].c);
    }
  // hm0 = dmvnorm.deriv(x = 0, Sigma = G, r)
  const double dens0 = std::exp(cst - 0.5 * 0.0);
  double H0[16];
  hermite2(r, 0.0, 0.0, Gi.m11, Gi.m12, Gi.m22, H0);
  const double sgn = (r % 2) ? -1.0 : 1.0;
  const double nn = static_cast<double>(n) * n;
  const int full = 1 << r;
  for (int p = 0; p < full; ++p) {
    const int b = popcount(static_cast<unsigned>(p));
    const double hm0 = dens0 * (H0[b] * sgn);
    const double res = acc[b].val() * sgn;
    psi_full[p] = (2 * res + n * hm0) / nn;
  }
}

// ks massdist2d, writing into a column-major M1 x M2 array (index i2*M1 + i1),
// including its edge branches (the first branch lacks an upper check on ix1).
void massdist2d(const double* x1, const double* x2, int n, double a1, double a2,
                double b1, double b2, int M1, int M2, double* est) {
  const int ixmin1 = 0, ixmax1 = M1 - 2, ixmin2 = 0, ixmax2 = M2 - 2;
  const double xdelta1 = (b1 - a1) / (M1 - 1);
  const double xdelta2 = (b2 - a2) / (M2 - 1);
  const long tot = static_cast<long>(M1) * M2;
  std::fill(est, est + tot, 0.0);
  auto put = [&](long idx, double v) {
    if (idx >= 0 && idx < tot) est[idx] += v;
  };
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(x1[i]) || !std::isfinite(x2[i])) continue;
    const double xpos1 = (x1[i] - a1) / xdelta1;
    const double xpos2 = (x2[i] - a2) / xdelta2;
    const int ix1 = static_cast<int>(std::floor(xpos1));
    const int ix2 = static_cast<int>(std::floor(xpos2));
    const double fx1 = xpos1 - ix1, fx2 = xpos2 - ix2;
    const double wi = 1.0;
    if (ixmin1 <= ix1 && ixmin2 <= ix2 && ix2 <= ixmax2) {
      put(static_cast<long>(ix2) * M1 + ix1, wi * (1 - fx1) * (1 - fx2));
      put(static_cast<long>(ix2) * M1 + ix1 + 1, wi * fx1 * (1 - fx2));
      put(static_cast<long>(ix2 + 1) * M1 + ix1, wi * (1 - fx1) * fx2);
      put(static_cast<long>(ix2 + 1) * M1 + ix1 + 1, wi * fx1 * fx2);
    } else if (ix1 == ixmax1 + 1 && ixmin2 <= ix2 && ix2 <= ixmax2) {
      put(static_cast<long>(ix2) * M1 + ix1, wi * (1 - fx1) * (1 - fx2));
      put(static_cast<long>(ix2 + 1) * M1 + ix1, wi * (1 - fx1) * fx2);
    } else if (ixmin1 <= ix1 && ix1 <= ixmax1 && ix2 == ixmax2 + 1) {
      put(static_cast<long>(ix2) * M1 + ix1, wi * (1 - fx1) * (1 - fx2));
      put(static_cast<long>(ix2) * M1 + ix1 + 1, wi * fx1 * (1 - fx2));
    } else if (ix1 == ixmax1 + 1 && ix2 == ixmax2 + 1) {
      put(static_cast<long>(ix2) * M1 + ix1, wi * (1 - fx1) * (1 - fx2));
    }
  }
}

// Binned kfe. G = g^2 I is diagonal, so the kernel derivative factorises into a
// DOY part and a value part; the convolution is done separably over the
// non-empty bins (same sums as ks' FFT, minus its rounding noise).
void kfe_binned(const double* x1, const double* x2, int n, double g, int r,
                double* psi_full) {
  const int M = 151;  // default.bgridsize(2)
  const double g2 = g * g;
  const double hh = std::sqrt(g2);
  double mn1 = x1[0], mx1 = x1[0], mn2 = x2[0], mx2 = x2[0];
  for (int i = 1; i < n; ++i) {
    mn1 = std::min(mn1, x1[i]); mx1 = std::max(mx1, x1[i]);
    mn2 = std::min(mn2, x2[i]); mx2 = std::max(mx2, x2[i]);
  }
  const double a1 = mn1 - 3.7 * hh, b1 = mx1 + 3.7 * hh;
  const double a2 = mn2 - 3.7 * hh, b2 = mx2 + 3.7 * hh;
  std::vector<double> cnt(M * M);  // column-major: cnt[i2*M + i1]
  massdist2d(x1, x2, n, a1, a2, b1, b2, M, M, cnt.data());
  Acc nc;
  for (double v : cnt) nc.add(v);
  const double n_c = nc.val();
  const double delta1 = (b1 - a1) / (M - 1), delta2 = (b2 - a2) / (M - 1);
  const double lambda = std::sqrt(std::fabs(g2));
  const int L1 = std::min(static_cast<int>(std::ceil((4 + r) * lambda / delta1)), M - 1);
  const int L2 = std::min(static_cast<int>(std::ceil((4 + r) * lambda / delta2)), M - 1);
  const int N1 = 2 * L1 - 1, N2 = 2 * L2 - 1;
  const int sh1 = L1 - (static_cast<int>(std::nearbyint(N1 / 2.0)) + 1);
  const int sh2 = L2 - (static_cast<int>(std::nearbyint(N2 / 2.0)) + 1);

  const Chol U = chol2(M2{g2, 0.0, 0.0, g2});
  const M2 Gi = chol2inv(U);
  const double c0 = std::exp((-(std::log(U.u11) + std::log(U.u22))) - LOG2PI);
  // u[a][o1 + L1 - 1], v[b][o2 + L2 - 1]
  std::vector<double> u((r + 1) * N1), v((r + 1) * N2);
  auto fill1 = [&](int L, int N, double delta, double gii, double uii, std::vector<double>& out) {
    double P[16];
    for (int o = -(L - 1); o <= L - 1; ++o) {
      const double xv = delta * o;
      const double z = xv / uii;
      const double e = std::exp(-0.5 * (z * z));
      const double arg = gii * xv;
      P[0] = 1.0;
      if (r >= 1) P[1] = arg;
      for (int k = 2; k <= r; ++k) P[k] = arg * P[k - 1] - (gii * (k - 1)) * P[k - 2];
      for (int k = 0; k <= r; ++k) out[k * N + (o + L - 1)] = e * P[k];
    }
  };
  fill1(L1, N1, delta1, Gi.m11, U.u11, u);
  fill1(L2, N2, delta2, Gi.m22, U.u22, v);

  struct Bin { int i1, i2; double w; };
  std::vector<Bin> nz;
  for (int i2 = 0; i2 < M; ++i2)
    for (int i1 = 0; i1 < M; ++i1)
      if (cnt[i2 * M + i1] != 0.0) nz.push_back({i1, i2, cnt[i2 * M + i1]});

  // T_b(c1, m2) = sum_o2 v_b(o2) cnt(c1, m2 - o2 + sh2)   ->  m2 = j + o2 - sh2
  // R_a(c1, m2) = sum_m1 cnt(m1, m2) u_a(m1 - c1 + sh1)  ->  c1 = m1 - o1 + sh1
  std::vector<double> T((r + 1) * M * M, 0.0), R((r + 1) * M * M, 0.0);
  for (const Bin& bn : nz) {
    for (int o2 = -(L2 - 1); o2 <= L2 - 1; ++o2) {
      const int m2 = bn.i2 + o2 - sh2;
      if (m2 < 0 || m2 >= M) continue;
      for (int b = 0; b <= r; ++b)
        T[(b * M + bn.i1) * M + m2] += bn.w * v[b * N2 + (o2 + L2 - 1)];
    }
    for (int o1 = -(L1 - 1); o1 <= L1 - 1; ++o1) {
      const int c1 = bn.i1 - o1 + sh1;
      if (c1 < 0 || c1 >= M) continue;
      for (int a = 0; a <= r; ++a)
        R[(a * M + c1) * M + bn.i2] += bn.w * u[a * N1 + (o1 + L1 - 1)];
    }
  }
  const double sgn = (r % 2) ? -1.0 : 1.0;
  const double nn = static_cast<double>(n) * n;
  std::vector<double> S(r + 1);
  for (int b = 0; b <= r; ++b) {
    const int a = r - b;
    Acc s;
    const double* Ra = &R[a * M * M];
    const double* Tb = &T[b * M * M];
    for (int k = 0; k < M * M; ++k) s.add(Ra[k] * Tb[k]);
    // sum(counts * n * est) with est = (c0/n_c) * (...)
    S[b] = s.val() * (c0 / n_c) * n * sgn;
  }
  const int full = 1 << r;
  for (int p = 0; p < full; ++p) psi_full[p] = S[popcount(static_cast<unsigned>(p))] / nn;
}

void kfe(const double* x1, const double* x2, int n, double g, int r, bool binned,
         double* psi_full, int nthreads) {
  if (binned) kfe_binned(x1, x2, n, g, r, psi_full);
  else kfe_unbinned(x1, x2, n, g, r, psi_full, nthreads);
}

// ---------------------------------------------------------------------------
// stats::optim(method = "BFGS") : vmmin + central-difference gradient
// ---------------------------------------------------------------------------
template <class F>
void vmmin(int n, double* b, double* Fmin, F fminfn, int maxit, double abstol,
           double reltol) {
  const double stepredn = 0.2, acctol = 0.0001, reltest = 10.0;
  const double ndeps = 1e-3;
  auto fmingr = [&](const double* p, double* df) {
    double x[8];
    for (int i = 0; i < n; ++i) x[i] = p[i];
    for (int i = 0; i < n; ++i) {
      const double eps = ndeps;
      x[i] = p[i] + eps;
      const double val1 = fminfn(x);
      x[i] = p[i] - eps;
      const double val2 = fminfn(x);
      df[i] = (val1 - val2) / (2 * eps);
      if (!std::isfinite(df[i])) fail(E_OPTIM_FD);
      x[i] = p[i];
    }
  };
  double g[8], t[8], X[8], c[8], B[8][8];
  int count = 0, funcount, gradcount, ilast, iter = 0;
  double f, gradproj, s, steplength, D1, D2;
  bool accpoint, enough;
  if (maxit <= 0) { *Fmin = fminfn(b); return; }
  f = fminfn(b);
  if (!std::isfinite(f)) fail(E_OPTIM_INIT);
  *Fmin = f;
  funcount = gradcount = 1;
  fmingr(b, g);
  iter++;
  ilast = gradcount;
  do {
    if (ilast == gradcount) {
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) B[i][j] = 0.0;
        B[i][i] = 1.0;
      }
    }
    for (int i = 0; i < n; i++) { X[i] = b[i]; c[i] = g[i]; }
    gradproj = 0.0;
    for (int i = 0; i < n; i++) {
      s = 0.0;
      for (int j = 0; j <= i; j++) s -= B[i][j] * g[j];
      for (int j = i + 1; j < n; j++) s -= B[j][i] * g[j];
      t[i] = s;
      gradproj += s * g[i];
    }
    if (gradproj < 0.0) {
      steplength = 1.0;
      accpoint = false;
      do {
        count = 0;
        for (int i = 0; i < n; i++) {
          b[i] = X[i] + steplength * t[i];
          if (reltest + X[i] == reltest + b[i]) count++;
        }
        if (count < n) {
          f = fminfn(b);
          funcount++;
          accpoint = std::isfinite(f) && (f <= *Fmin + gradproj * steplength * acctol);
          if (!accpoint) steplength *= stepredn;
        }
      } while (!(count == n || accpoint));
      enough = (f > abstol) && std::fabs(f - *Fmin) > reltol * (std::fabs(*Fmin) + reltol);
      if (!enough) { count = n; *Fmin = f; }
      if (count < n) {
        *Fmin = f;
        fmingr(b, g);
        gradcount++;
        iter++;
        D1 = 0.0;
        for (int i = 0; i < n; i++) {
          t[i] = steplength * t[i];
          c[i] = g[i] - c[i];
          D1 += t[i] * c[i];
        }
        if (D1 > 0) {
          D2 = 0.0;
          for (int i = 0; i < n; i++) {
            s = 0.0;
            for (int j = 0; j <= i; j++) s += B[i][j] * c[j];
            for (int j = i + 1; j < n; j++) s += B[j][i] * c[j];
            X[i] = s;
            D2 += s * c[i];
          }
          D2 = 1.0 + D2 / D1;
          for (int i = 0; i < n; i++)
            for (int j = 0; j <= i; j++)
              B[i][j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1;
        } else {
          ilast = gradcount;
        }
      } else {
        if (ilast < gradcount) { count = 0; ilast = gradcount; }
      }
    } else {
      count = 0;
      if (ilast == gradcount) count = n;
      else ilast = gradcount;
    }
    if (iter >= maxit) break;
    if (gradcount - ilast > 2 * n) ilast = gradcount;
  } while (count != n || ilast != gradcount);
  (void)funcount;
}

// ---------------------------------------------------------------------------
// ks::Hpi(x) with defaults: nstage = 2, pilot = "samse", pre = "sphere",
// binned = n > 500, optim BFGS.
// ---------------------------------------------------------------------------
M2 hpi_impl(const double* x1, const double* x2, int n, int nthreads = 1) {
  const bool binned = n > 500;
  const M2 S = var2(x1, x2, n);
  const M2 Sinv12 = sqrtm_sym(chol2inv(chol2(S)));
  std::vector<double> xs1(n), xs2(n);
  for (int i = 0; i < n; ++i) {  // x %*% Sinv12
    xs1[i] = Sinv12.m11 * x1[i] + Sinv12.m21 * x2[i];
    xs2[i] = Sinv12.m12 * x1[i] + Sinv12.m22 * x2[i];
  }
  const M2 S12 = sqrtm_sym(S);

  // psifun2(x.star, pilot = "samse")
  const M2 Ss = var2(xs1.data(), xs2.data(), n);
  const double g6 = gsamse(Ss, n, 6, 1, nullptr);
  double psi6[64];
  kfe(xs1.data(), xs2.data(), n, g6, 6, binned, psi6, nthreads);
  const double g4 = gsamse(Ss, n, 4, 2, psi6);
  double psi4[16];
  kfe(xs1.data(), xs2.data(), n, g4, 4, binned, psi4, nthreads);
  // psi2r4.mat <- invvec(psi.fun): Psi(i,j) = psi4[(j-1)*4 + (i-1)]

  // Hstart <- matrix.sqrt(Hns(x.star))
  const double coef = std::pow(4.0 / (n * 4.0), 2.0 / 6.0);
  const M2 Hns{coef * Ss.m11, coef * Ss.m21, coef * Ss.m12, coef * Ss.m22};
  const M2 Hst = sqrtm_sym(Hns);
  double par[3] = {Hst.m11, Hst.m21, Hst.m22};  // vech

  auto pi_temp = [&](const double* v) -> double {
    const M2 L{v[0], v[1], v[1], v[2]};
    const M2 H = mul(L, L);
    chol2(H);  // chol2inv(chol(H)): errors when H is not positive definite
    const double dh = std::sqrt(det2(H));
    const double int_var = 1.0 / (dh * n) * 1.0 * 0.25 * PI_INV;
    const double vh[4] = {H.m11, H.m21, H.m12, H.m22};
    double z[4];
    for (int j = 0; j < 4; ++j) {
      double tmp = 0.0;
      for (int i = 0; i < 4; ++i) tmp += psi4[j * 4 + i] * vh[i];
      z[j] = tmp;
    }
    double q = 0.0;
    for (int j = 0; j < 4; ++j) q = q + vh[j] * z[j];
    return int_var + 0.25 * q;
  };
  double fmin;
  vmmin(3, par, &fmin, pi_temp, 100, -std::numeric_limits<double>::infinity(),
        1.490116119384765625e-08);
  const M2 L{par[0], par[1], par[1], par[2]};
  const M2 Hstar = mul(L, L);
  return mul(mul(S12, Hstar), S12);
}

// ---------------------------------------------------------------------------
// ks::kde on the 365 x 500 grid. est is row-major [doy][val].
// ---------------------------------------------------------------------------
struct Grid {
  double gx[NDOY];
  double gy[NVAL];
};

void make_grid(double lo, double hi, Grid& g) {
  seq_len_out(1.0, 365.0, NDOY, g.gx);
  seq_len_out(lo, hi, NVAL, g.gy);
}

// number of grid points <= v
inline int count_le(const double* grid, int len, double v) {
  return static_cast<int>(std::upper_bound(grid, grid + len, v) - grid);
}

// kde.grid.2d (exact, n <= 500)
void kde_exact(const double* x1, const double* x2, int n, const M2& H, const Grid& gr,
               double* est, const Options& opt) {
  std::fill(est, est + NDOY * NVAL, 0.0);
  const M2 Hs = sqrtm_sym(H);
  const double tol1 = 3.7 * Hs.m11, tol2 = 3.7 * Hs.m22;
  Chol U;
  const bool pd = chol2_try(H, U);
  const double cst = pd ? (-(std::log(U.u11) + std::log(U.u22))) - LOG2PI : 0.0;
  // Chunks of DOY rows; every cell still sums the points in order.
  const int RB = 8, NCH = (NDOY + RB - 1) / RB;
  parallel_chunks(NCH, opt.threads, [&](int ch) {
  const int r0 = ch * RB, r1 = std::min(NDOY, r0 + RB);
  std::vector<double> z2b(NVAL);
  for (int i = 0; i < n; ++i) {
    const double xi1 = x1[i], xi2 = x2[i];
    int lo1 = std::max(count_le(gr.gx, NDOY, xi1 - tol1), 1);
    int hi1 = count_le(gr.gx, NDOY, xi1 + tol1);
    int lo2 = std::max(count_le(gr.gy, NVAL, xi2 - tol2), 1);
    int hi2 = count_le(gr.gy, NVAL, xi2 + tol2);
    if (hi1 == 0) { lo1 = hi1 = 1; }  // R's lo:0 == c(1, 0) -> index 1 only
    if (hi2 == 0) { lo2 = hi2 = 1; }
    lo1 = std::max(lo1, r0 + 1);
    hi1 = std::min(hi1, r1);
    if (lo1 > hi1) continue;
    if (!pd) {  // mvtnorm::dmvnorm when chol fails: 0, or Inf at the mean
      for (int d1 = lo1 - 1; d1 < hi1; ++d1)
        for (int d2 = lo2 - 1; d2 < hi2; ++d2)
          if (gr.gx[d1] == xi1 && gr.gy[d2] == xi2)
            est[d1 * NVAL + d2] += std::numeric_limits<double>::infinity();
      continue;
    }
    for (int d2 = lo2 - 1; d2 < hi2; ++d2) z2b[d2] = gr.gy[d2] - xi2;
    for (int d1 = lo1 - 1; d1 < hi1; ++d1) {
      const double z1 = (gr.gx[d1] - xi1) / U.u11;
      const double off = U.u12 * z1;
      const double zz1 = z1 * z1;
      double* row = est + d1 * NVAL;
      if (!opt.fast_exp) {
        for (int d2 = lo2 - 1; d2 < hi2; ++d2) {
          const double z2 = (z2b[d2] - off) / U.u22;
          row[d2] += std::exp(cst - 0.5 * (zz1 + z2 * z2));
        }
      } else {
        // exp recurrence from the column peak outwards
        const double dy = (gr.gy[NVAL - 1] - gr.gy[0]) / (NVAL - 1);
        const double s = dy / U.u22;
        const double q = std::exp(-s * s);
        int k0 = static_cast<int>(std::lround((xi2 + off - gr.gy[0]) / dy));
        k0 = std::min(std::max(k0, lo2 - 1), hi2 - 1);
        const double z0 = (z2b[k0] - off) / U.u22;
        const double f0 = std::exp(cst - 0.5 * (zz1 + z0 * z0));
        row[k0] += f0;
        double f = f0, rho = std::exp(-(s * z0 + 0.5 * s * s));
        for (int d2 = k0 + 1; d2 < hi2 && f != 0.0; ++d2) {
          f *= rho;
          rho *= q;
          row[d2] += f;
        }
        f = f0;
        double sig = std::exp(s * z0 - 0.5 * s * s);
        for (int d2 = k0 - 1; d2 >= lo2 - 1 && f != 0.0; --d2) {
          f *= sig;
          sig *= q;
          row[d2] += f;
        }
      }
    }
  }
  });
  for (int k = 0; k < NDOY * NVAL; ++k) est[k] = est[k] / n;
}

// out[m1][m2] = sum_o K[o1+L1-1][o2+L2-1] * cnt[m1-o1+sh1][m2-o2+sh2]
// (symconv.nd's alignment, including its round(N/2) shift), via real FFTs.
void conv_fft(const std::vector<double>& K, int L1, int L2, const std::vector<double>& cnt,
              int M1, int M2, int sh1, int sh2, double* out, int nthreads = 1) {
  using pocketfft::detail::util;
  using cd = std::complex<double>;
  const int N1 = 2 * L1 - 1, N2 = 2 * L2 - 1;
  const size_t P1 = util::good_size_real(static_cast<size_t>(M1 + N1 - 1));
  const size_t P2 = util::good_size_real(static_cast<size_t>(M2 + N2 - 1));
  const size_t P2h = P2 / 2 + 1;
  std::vector<cd> A(P1 * P2h), B(P1 * P2h);
  const pocketfft::stride_t sr{static_cast<ptrdiff_t>(P2 * sizeof(double)), sizeof(double)};
  const pocketfft::stride_t sc{static_cast<ptrdiff_t>(P2h * sizeof(cd)), sizeof(cd)};
  const int RB = 32;   // rows per chunk
  const int CB = 16;   // columns per chunk
  const int ncc = static_cast<int>((P2h + CB - 1) / CB);
  auto rows_r2c = [&](int rows, int cols, const double* src, std::vector<cd>& dst) {
    const int nch = (rows + RB - 1) / RB;
    parallel_chunks(nch, nthreads, [&](int ch) {
      const int r0 = ch * RB, r1 = std::min(rows, r0 + RB);
      std::vector<double> rb(static_cast<size_t>(r1 - r0) * P2, 0.0);
      for (int i = r0; i < r1; ++i)
        std::memcpy(&rb[(i - r0) * P2], src + static_cast<size_t>(i) * cols, cols * sizeof(double));
      pocketfft::r2c<double>({static_cast<size_t>(r1 - r0), P2}, sr, sc, 1, pocketfft::FORWARD,
                             rb.data(), dst.data() + static_cast<size_t>(r0) * P2h, 1.0);
    });
  };
  auto cols_c2c = [&](std::vector<cd>& a, bool fwd) {
    parallel_chunks(ncc, nthreads, [&](int ch) {
      const size_t c0 = static_cast<size_t>(ch) * CB, w = std::min<size_t>(CB, P2h - c0);
      pocketfft::c2c<double>({P1, w}, sc, sc, {0}, fwd, a.data() + c0, a.data() + c0, 1.0);
    });
  };
  rows_r2c(N1, N2, K.data(), A);
  rows_r2c(M1, M2, cnt.data(), B);
  cols_c2c(A, pocketfft::FORWARD);
  cols_c2c(B, pocketfft::FORWARD);
  for (size_t k = 0; k < A.size(); ++k) A[k] *= B[k];
  cols_c2c(A, pocketfft::BACKWARD);
  const int t1 = L1 - 1 + sh1, t2 = L2 - 1 + sh2;
  const double fct = 1.0 / (static_cast<double>(P1) * P2);
  const int nch = (M1 + RB - 1) / RB;
  parallel_chunks(nch, nthreads, [&](int ch) {
    const int r0 = ch * RB, r1 = std::min(M1, r0 + RB);
    std::vector<double> ob(static_cast<size_t>(r1 - r0) * P2);
    pocketfft::c2r<double>({static_cast<size_t>(r1 - r0), P2}, sc, sr, 1, pocketfft::BACKWARD,
                           A.data() + static_cast<size_t>(t1 + r0) * P2h, ob.data(), fct);
    for (int m1 = r0; m1 < r1; ++m1)
      std::memcpy(out + static_cast<size_t>(m1) * M2, &ob[static_cast<size_t>(m1 - r0) * P2 + t2],
                  M2 * sizeof(double));
  });
}

// kdde.binned (n > 500): truncate to the grid, linear binning, FFT convolution
void kde_binned(const double* x1, const double* x2, int n, const M2& H, double lo,
                double hi, double* est, int* warn, int nthreads) {
  std::vector<double> t1, t2;
  t1.reserve(n);
  t2.reserve(n);
  for (int i = 0; i < n; ++i) {
    if (x1[i] > 365.0 || x2[i] > hi) *warn |= W_GT_XMAX;
    if (x1[i] < 1.0 || x2[i] < lo) *warn |= W_LT_XMIN;
    if (x1[i] <= 365.0 && x2[i] <= hi && x1[i] >= 1.0 && x2[i] >= lo) {
      t1.push_back(x1[i]);
      t2.push_back(x2[i]);
    }
  }
  const int nt = static_cast<int>(t1.size());
  std::vector<double> cm(NDOY * NVAL);  // column-major
  massdist2d(t1.data(), t2.data(), nt, 1.0, lo, 365.0, hi, NDOY, NVAL, cm.data());
  std::vector<double> cnt(NDOY * NVAL);  // row-major
  Acc nc;
  for (int i2 = 0; i2 < NVAL; ++i2)
    for (int i1 = 0; i1 < NDOY; ++i1) {
      const double v = cm[i2 * NDOY + i1];
      cnt[i1 * NVAL + i2] = v;
      nc.add(v);
    }
  const double n_c = nc.val();
  const double delta1 = (365.0 - 1.0) / (NDOY - 1), delta2 = (hi - lo) / (NVAL - 1);
  const double lambda = lambda_max(H);
  const int L1 = std::min(static_cast<int>(std::ceil(4 * lambda / delta1)), NDOY - 1);
  const int L2 = std::min(static_cast<int>(std::ceil(4 * lambda / delta2)), NVAL - 1);
  const int N1 = 2 * L1 - 1, N2 = 2 * L2 - 1;
  const int sh1 = L1 - (static_cast<int>(std::nearbyint(N1 / 2.0)) + 1);
  const int sh2 = L2 - (static_cast<int>(std::nearbyint(N2 / 2.0)) + 1);
  std::vector<double> K(static_cast<size_t>(N1) * N2);
  Chol U;
  if (chol2_try(H, U)) {
    const double cst = (-(std::log(U.u11) + std::log(U.u22))) - LOG2PI;
    for (int o1 = -(L1 - 1); o1 <= L1 - 1; ++o1) {
      const double z1 = (delta1 * o1) / U.u11;
      for (int o2 = -(L2 - 1); o2 <= L2 - 1; ++o2) {
        const double z2 = (delta2 * o2 - U.u12 * z1) / U.u22;
        K[static_cast<size_t>(o1 + L1 - 1) * N2 + (o2 + L2 - 1)] =
            std::exp(cst - 0.5 * (z1 * z1 + z2 * z2)) / n_c;
      }
    }
  } else {
    K[static_cast<size_t>(L1 - 1) * N2 + (L2 - 1)] = std::numeric_limits<double>::infinity();
  }
  conv_fft(K, L1, L2, cnt, NDOY, NVAL, sh1, sh2, est, nthreads);
}

void kde_impl(const double* x1, const double* x2, int n, const M2& H, double lo, double hi,
              double* est, int* warn, const Options& opt) {
  if (n > 500) {
    kde_binned(x1, x2, n, H, lo, hi, est, warn, opt.threads);
  } else {
    Grid gr;
    make_grid(lo, hi, gr);
    kde_exact(x1, x2, n, H, gr, est, opt);
  }
}

// ---------------------------------------------------------------------------
// npphen: shared reference-curve computation
// ---------------------------------------------------------------------------
inline double dgs(double doy) {  // DOGS[, 2] lookup for h = 2
  const int d = static_cast<int>(doy);
  return d <= 181 ? d + 184.0 : d - 181.0;
}

// lubridate::yday -> DOY, 366 -> 365
inline double fix366(double d) { return (d == 366.0) ? 365.0 : d; }

struct Fit {
  std::vector<double> K1Con;  // row-major [doy][val]
  double maxy[NDOY];
  int first, last;            // first / last non-NA DOY (1-based)
  double gy[NVAL];            // K1$eval.points[[2]]
};

// D1 = cbind(DOY, x) (DOY already DOGS-mapped when h = 2). Everything from
// Hpi(na.omit(D1)) to the MAXY loop.
void fit_reference(const std::vector<double>& D1doy, const std::vector<double>& D1x,
                   double lo, double hi, Fit& fit, int* warn, const Options& opt) {
  const int nrow = static_cast<int>(D1x.size());
  std::vector<double> a1, a2;
  a1.reserve(nrow);
  a2.reserve(nrow);
  for (int i = 0; i < nrow; ++i)
    if (!isna(D1doy[i]) && !isna(D1x[i])) { a1.push_back(D1doy[i]); a2.push_back(D1x[i]); }
  const int n = static_cast<int>(a1.size());
  M2 H = hpi_impl(a1.data(), a2.data(), n, opt.threads);
  H.m12 = H.m21;  // Hmat[1, 2] <- Hmat[2, 1]

  std::vector<double> est(NDOY * NVAL);
  kde_impl(a1.data(), a2.data(), n, H, lo, hi, est.data(), warn, opt);
  // K1$eval.points[[2]]: seq(lo, hi, length = 500) in both code paths
  seq_len_out(lo, hi, NVAL, fit.gy);

  fit.K1Con.assign(NDOY * NVAL, 0.0);
  for (int j = 0; j < NDOY; ++j) {
    const double* er = &est[j * NVAL];
    Acc s;
    for (int k = 0; k < NVAL; ++k) s.add(er[k]);
    const double Kdiv = s.val();
    double* kr = &fit.K1Con[j * NVAL];
    if (Kdiv == 0) {
      for (int k = 0; k < NVAL; ++k) kr[k] = 0.0;
    } else {
      for (int k = 0; k < NVAL; ++k) kr[k] = er[k] / Kdiv;
    }
  }
  // first / last DOY with a non-NA value (from the full D1)
  double fmin = std::numeric_limits<double>::infinity(), fmax = -fmin;
  bool na_doy = false;
  for (int i = 0; i < nrow; ++i) {
    if (isna(D1x[i])) continue;
    if (isna(D1doy[i])) { na_doy = true; continue; }
    fmin = std::min(fmin, D1doy[i]);
    fmax = std::max(fmax, D1doy[i]);
  }
  if (na_doy) fail(E_IF_NA);  // min(...) is NA -> if (i < NA)
  fit.first = static_cast<int>(fmin);
  fit.last = static_cast<int>(fmax);
  for (int i = 0; i < NDOY; ++i) {
    const double* kr = &fit.K1Con[i * NVAL];
    double mx = kr[0];
    bool nan = std::isnan(mx);
    for (int k = 1; k < NVAL; ++k) {
      if (std::isnan(kr[k])) nan = true;
      else if (kr[k] > mx || std::isnan(mx)) mx = kr[k];
    }
    double m = nan ? NA : mx;
    if (!nan) {
      int cnt = 0, at = -1;
      for (int k = 0; k < NVAL; ++k)
        if (kr[k] == mx) { if (cnt == 0) at = k; ++cnt; }
      if (cnt > 1) m = NA;
      else if (cnt == 1) m = fit.gy[at];
    }
    const int doy = i + 1;
    if (doy < fit.first) m = NA;
    if (doy > fit.last) m = NA;
    fit.maxy[i] = m;
  }
}

// all(x < lo) [no na.rm] | all(x > hi, na.rm = TRUE) -> 1 TRUE, 0 FALSE, -1 NA
int early_range_check(const double* x, int n, double lo, double hi) {
  bool any_false = false, any_na = false;
  for (int i = 0; i < n; ++i) {
    if (isna(x[i])) any_na = true;
    else if (!(x[i] < lo)) any_false = true;
  }
  const int A = any_false ? 0 : (any_na ? -1 : 1);
  bool B = true;
  for (int i = 0; i < n; ++i)
    if (!isna(x[i]) && !(x[i] > hi)) { B = false; break; }
  if (B) return 1;
  return A;
}

// length(unique(D1[, 2])) < 10 | (nrow(D1) - sum(is.na(D1))) < 0.1 * nrow(D1)
bool too_few(const std::vector<double>& doy, const std::vector<double>& x) {
  const int nrow = static_cast<int>(x.size());
  std::vector<double> v;
  v.reserve(nrow);
  bool has_na = false;
  int nas = 0;
  for (int i = 0; i < nrow; ++i) {
    if (isna(x[i])) { has_na = true; ++nas; } else v.push_back(x[i] == 0.0 ? 0.0 : x[i]);
    if (isna(doy[i])) ++nas;
  }
  std::sort(v.begin(), v.end());
  const size_t nu = static_cast<size_t>(std::unique(v.begin(), v.end()) - v.begin()) + (has_na ? 1 : 0);
  return nu < 10 || (nrow - nas) < 0.1 * nrow;
}

void map_dgs(std::vector<double>& doy) {
  for (double& d : doy) {
    if (isna(d)) fail(E_REPL0);
    d = dgs(d);
  }
}

int days_store[5][365];
struct DaysInit {
  DaysInit() {
    for (int k = 0; k < 365; ++k) days_store[F_DAILY][k] = k + 1;
    for (int k = 0; k < 46; ++k) days_store[F_8DAY][k] = 1 + 8 * k;
    for (int k = 0; k < 23; ++k) days_store[F_16DAY][k] = 1 + 16 * k;
    const int bw[24] = {1, 15, 32, 46, 60, 74, 91, 105, 121, 135, 152, 166,
                        182, 196, 213, 227, 244, 258, 274, 288, 305, 319, 335, 349};
    for (int k = 0; k < 24; ++k) days_store[F_BIWEEKLY][k] = bw[k];
    const int mo[12] = {15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349};
    for (int k = 0; k < 12; ++k) days_store[F_MONTHLY][k] = mo[k];
  }
} days_init;

// ---------------------------------------------------------------------------
// cumulative relative frequency surface (h2d$cumDensity), with R's
// as.character()-keyed lookup: values equal to 15 significant digits share the
// cumulative sum of the largest of them.
// ---------------------------------------------------------------------------
inline bool same15(double a, double b) {
  if (a == b) return true;
  const double m = std::max(std::fabs(a), std::fabs(b));
  if (std::fabs(a - b) > 1e-14 * m) return false;
  char sa[40], sb[40];
  std::snprintf(sa, sizeof sa, "%.15g", a == 0.0 ? 0.0 : a);
  std::snprintf(sb, sizeof sb, "%.15g", b == 0.0 ? 0.0 : b);
  return std::strcmp(sa, sb) == 0;
}

class CumDensity {
 public:
  // density: 365*500 values (any order). Only values >= min_needed are sorted.
  CumDensity(const std::vector<double>& density, double min_needed) {
    // the cumulative sum of the unique values in decreasing order
    double thr = min_needed;
    if (std::isfinite(thr)) thr = thr - std::fabs(thr) * 2e-14;
    vals_.reserve(density.size());
    for (double v : density)
      if (!(v < thr)) vals_.push_back(v == 0.0 ? 0.0 : v);
    std::sort(vals_.begin(), vals_.end(), std::greater<double>());
    vals_.erase(std::unique(vals_.begin(), vals_.end()), vals_.end());
    cum_.resize(vals_.size());
    Acc s;
    for (size_t k = 0; k < vals_.size(); ++k) { s.add(vals_[k]); cum_[k] = s.val(); }
  }
  double lookup(double v) const {
    if (v == 0.0) v = 0.0;
    // position of v in the decreasing unique list
    auto it = std::lower_bound(vals_.begin(), vals_.end(), v, std::greater<double>());
    size_t pos = static_cast<size_t>(it - vals_.begin());
    if (pos >= vals_.size() || vals_[pos] != v) return NA;  // not covered (should not happen)
    while (pos > 0 && same15(vals_[pos - 1], v)) --pos;   // first element with the same name
    return cum_[pos];
  }

 private:
  std::vector<double> vals_, cum_;
};

}  // namespace

// ===========================================================================
// public API
// ===========================================================================
int freq_len(int freq) {
  switch (freq) {
    case F_DAILY: return 365;
    case F_8DAY: return 46;
    case F_16DAY: return 23;
    case F_BIWEEKLY: return 24;
    case F_MONTHLY: return 12;
    default: return 0;
  }
}
const int* freq_days(int freq) { return days_store[freq]; }

int hpi(const double* x1, const double* x2, int n, double* H) {
  try {
    M2 h = hpi_impl(x1, x2, n);
    H[0] = h.m11; H[1] = h.m21; H[2] = h.m12; H[3] = h.m22;
    return OK;
  } catch (const Fail& f) {
    return f.code;
  } catch (...) {
    return E_INTERNAL;
  }
}

int kde_grid(const double* x1, const double* x2, int n, const double* H, double lo,
             double hi, double* est, int* warn, const Options& opt) {
  try {
    std::vector<double> e(NDOY * NVAL);
    kde_impl(x1, x2, n, M2{H[0], H[1], H[2], H[3]}, lo, hi, e.data(), warn, opt);
    for (int i = 0; i < NDOY; ++i)
      for (int k = 0; k < NVAL; ++k) est[k * NDOY + i] = e[i * NVAL + k];
    return OK;
  } catch (const Fail& f) {
    return f.code;
  } catch (...) {
    return E_INTERNAL;
  }
}

static int phen_impl(const double* x, const double* doy, int n, int h, int freq,
                     double lo, double hi, double* out, int* warn, const Options& opt,
                     bool phen_bug) {
  if (!(lo <= hi)) return E_RGE_ORDER;
  if (freq < 0 || freq > 4) return E_FREQ;
  const int nGS = freq_len(freq);
  auto na_out = [&]() -> int {
    if (phen_bug && freq == F_BIWEEKLY) return E_NGS;
    for (int k = 0; k < nGS; ++k) out[k] = NA;
    *warn |= W_EARLY_NA;
    return OK;
  };
  bool all_na = true;
  for (int i = 0; i < n; ++i) if (!isna(x[i])) { all_na = false; break; }
  if (all_na) return na_out();
  const int rc = early_range_check(x, n, lo, hi);
  if (rc < 0) return E_IF_NA;
  if (rc == 1) return na_out();
  std::vector<double> D1doy(n), D1x(x, x + n);
  for (int i = 0; i < n; ++i) D1doy[i] = fix366(doy[i]);
  if (too_few(D1doy, D1x)) return na_out();
  if (h != 1 && h != 2) return E_H;
  if (h == 2) map_dgs(D1doy);
  Fit fit;
  fit_reference(D1doy, D1x, lo, hi, fit, warn, opt);
  const int* days = freq_days(freq);
  for (int k = 0; k < nGS; ++k) out[k] = fit.maxy[days[k] - 1];
  return OK;
}

int phen(const double* x, const double* doy, int n, int h, int freq, double lo, double hi,
         double* out, int* warn, const Options& opt, bool npphen_phen_bug) {
  try {
    return phen_impl(x, doy, n, h, freq, lo, hi, out, warn, opt, npphen_phen_bug);
  } catch (const Fail& f) {
    return f.code;
  } catch (...) {
    return E_INTERNAL;
  }
}

static int extreme_impl(const double* x, const double* doy, int n, int h, int ref_min,
                        int ref_max, int ref_len, int ano_min, int ano_max, int ano_len_arg,
                        double lo, double hi, int output, double rfd, double* out,
                        int* out_len, int* warn, const Options& opt) {
  if (!(lo <= hi)) return E_RGE_ORDER;
  if (n < ref_len || n < ano_len_arg) return E_REF_ANO_LEN;
  if (output < 0 || output > 3) return E_OUTPUT;
  const int ano_len = ano_max - ano_min + 1;
  const int len2 = 2 * ano_len;
  if (ref_min >= ref_max || ano_min > ano_max) return E_REF_ANO_ORDER;
  const int nout = (output == O_BOTH) ? len2 : ano_len;
  *out_len = nout;
  auto na_out = [&]() -> int {
    for (int k = 0; k < nout; ++k) out[k] = NA;
    *warn |= W_EARLY_NA;
    return OK;
  };
  bool all_na = true;
  for (int i = 0; i < n; ++i) if (!isna(x[i])) { all_na = false; break; }
  if (all_na) return na_out();
  {
    bool all_lt = true, all_gt = true;
    for (int i = 0; i < n; ++i) {
      if (isna(x[i])) continue;
      if (!(x[i] < lo)) all_lt = false;
      if (!(x[i] > hi)) all_gt = false;
    }
    if (all_lt || all_gt) return na_out();
  }
  // R indexing x[a:b] with 1-based a..b; beyond length -> NA
  auto take = [&](const double* v, int a, int b, std::vector<double>& dst, bool is_doy) {
    dst.clear();
    for (int i = a; i <= b; ++i) {
      if (i < 1) fail(E_INTERNAL);
      double val = (i <= n) ? v[i - 1] : NA;
      dst.push_back(is_doy ? fix366(val) : val);
    }
  };
  std::vector<double> D1doy, D1x, D2doy, D2x;
  take(doy, ref_min, ref_max, D1doy, true);
  take(x, ref_min, ref_max, D1x, false);
  take(doy, ano_min, ano_max, D2doy, true);
  take(x, ano_min, ano_max, D2x, false);
  if (too_few(D1doy, D1x)) return na_out();
  bool d2_all_na = true;
  for (double v : D2x) if (!isna(v)) { d2_all_na = false; break; }
  if (d2_all_na) return na_out();
  if (h != 1 && h != 2) return E_H;
  if (h == 2) map_dgs(D1doy);
  Fit fit;
  fit_reference(D1doy, D1x, lo, hi, fit, warn, opt);
  if (h == 2) map_dgs(D2doy);

  const int nD2 = static_cast<int>(D2x.size());
  std::vector<double> Anoma(nD2), rfdv(nD2, NA);
  // rowAnom2 and the cells to look up
  std::vector<int> col(nD2, -1);
  for (int i = 0; i < nD2; ++i) {
    const double v = D2x[i];
    const double dd = D2doy[i];
    const double m = (isna(dd) ? NA : fit.maxy[static_cast<int>(dd) - 1]);
    Anoma[i] = v - m;
    if (isna(v)) continue;
    double best = std::fabs(fit.gy[0] - v);
    int at = 0;
    for (int k = 1; k < NVAL; ++k) {
      const double dk = std::fabs(fit.gy[k] - v);
      if (dk < best) { best = dk; at = k; }
    }
    col[i] = at;
  }
  // h2d$density <- K1Con / sum(K1Con)
  Acc tot;
  for (double v : fit.K1Con) tot.add(v);
  const double total = tot.val();
  std::vector<double> dens(fit.K1Con.size());
  for (size_t k = 0; k < dens.size(); ++k) dens[k] = fit.K1Con[k] / total;
  double need = std::numeric_limits<double>::infinity();
  std::vector<double> qv(nD2, NA);
  for (int i = 0; i < nD2; ++i) {
    if (col[i] < 0 || isna(D2doy[i])) continue;
    const int r = static_cast<int>(D2doy[i]);
    if (r < fit.first || r > fit.last) continue;  // cumDensity rows set to NA
    qv[i] = dens[(r - 1) * NVAL + col[i]];
    need = std::min(need, qv[i]);
  }
  if (std::isfinite(need)) {
    CumDensity cd(dens, need);
    for (int i = 0; i < nD2; ++i)
      if (!isna(qv[i])) rfdv[i] = cd.lookup(qv[i]);
  }
  std::vector<double> perc(nD2);
  for (int i = 0; i < nD2; ++i) perc[i] = isna(rfdv[i]) ? NA : std::nearbyint(100 * rfdv[i]);
  const double rfd100 = rfd * 100;
  switch (output) {
    case O_BOTH:
      for (int i = 0; i < ano_len; ++i) { out[i] = Anoma[i]; out[ano_len + i] = perc[i]; }
      break;
    case O_ANOMALIES:
      for (int i = 0; i < ano_len; ++i) out[i] = Anoma[i];
      break;
    case O_RFD:
      for (int i = 0; i < ano_len; ++i) out[i] = perc[i];
      break;
    case O_CLEAN:
      if (rfd100 == 0) return E_RFD0;
      for (int i = 0; i < ano_len; ++i)
        out[i] = (isna(perc[i]) || perc[i] >= rfd100) ? Anoma[i] : NA;
      break;
  }
  return OK;
}

int extreme_anom(const double* x, const double* doy, int n, int h, int ref_min, int ref_max,
                 int ref_len, int ano_min, int ano_max, int ano_len, double lo, double hi,
                 int output, double rfd, double* out, int* out_len, int* warn,
                 const Options& opt) {
  try {
    return extreme_impl(x, doy, n, h, ref_min, ref_max, ref_len, ano_min, ano_max, ano_len,
                        lo, hi, output, rfd, out, out_len, warn, opt);
  } catch (const Fail& f) {
    return f.code;
  } catch (...) {
    return E_INTERNAL;
  }
}

static int kplot_impl(const double* x, const double* doy, int n, int h, double lo, double hi,
                      double* maxy, double* cumdens, int* na_result, int* warn,
                      const Options& opt) {
  *na_result = 0;
  if (!(lo <= hi)) return E_RGE_ORDER;
  bool all_na = true;
  for (int i = 0; i < n; ++i) if (!isna(x[i])) { all_na = false; break; }
  if (all_na) return E_ALL_NA;
  const int rc = early_range_check(x, n, lo, hi);
  if (rc < 0) return E_IF_NA;
  if (rc == 1) return E_RGE_X;
  std::vector<double> D1doy(n), D1x(x, x + n);
  for (int i = 0; i < n; ++i) D1doy[i] = fix366(doy[i]);
  if (too_few(D1doy, D1x)) { *na_result = 1; *warn |= W_EARLY_NA; return OK; }
  if (h != 1 && h != 2) return E_H;
  if (h == 2) map_dgs(D1doy);
  Fit fit;
  fit_reference(D1doy, D1x, lo, hi, fit, warn, opt);
  for (int i = 0; i < NDOY; ++i) maxy[i] = fit.maxy[i];
  Acc tot;
  for (double v : fit.K1Con) tot.add(v);
  const double total = tot.val();
  std::vector<double> dens(fit.K1Con.size());
  for (size_t k = 0; k < dens.size(); ++k) dens[k] = fit.K1Con[k] / total;
  CumDensity cd(dens, -std::numeric_limits<double>::infinity());
  for (int i = 0; i < NDOY; ++i) {
    const bool masked = (i + 1 < fit.first) || (i + 1 > fit.last);
    for (int k = 0; k < NVAL; ++k)
      cumdens[k * NDOY + i] = masked ? NA : cd.lookup(dens[i * NVAL + k]);
  }
  return OK;
}

int phen_kplot(const double* x, const double* doy, int n, int h, double lo, double hi,
               double* maxy, double* cumdens, int* na_result, int* warn, const Options& opt) {
  try {
    return kplot_impl(x, doy, n, h, lo, hi, maxy, cumdens, na_result, warn, opt);
  } catch (const Fail& f) {
    return f.code;
  } catch (...) {
    return E_INTERNAL;
  }
}

// --- parallel maps ----------------------------------------------------------------
template <class Fn>
static int run_parallel(int ncell, int nthreads, Fn fn, int* err_cell) {
  if (nthreads <= 0) nthreads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
  nthreads = std::max(1, std::min(nthreads, ncell));
  std::atomic<int> next{0};
  std::atomic<int> err{OK};
  std::atomic<int> errc{-1};
  auto worker = [&]() {
    while (err.load() == OK) {
      const int i = next.fetch_add(1);
      if (i >= ncell) break;
      const int rc = fn(i);
      if (rc != OK) {
        int expected = OK;
        if (err.compare_exchange_strong(expected, rc)) errc.store(i);
      }
    }
  };
  if (nthreads == 1) {
    worker();
  } else {
    std::vector<std::thread> pool;
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
  }
  if (err_cell) *err_cell = errc.load();
  return err.load();
}

int phen_map(const double* X, int ncell, int nt, const double* doy, int h, int freq,
             double lo, double hi, int nthreads, double* out, int* err_cell,
             const Options& opt_in) {
  const int nGS = freq_len(freq);
  if (nGS == 0) return E_FREQ;
  Options inner = opt_in;
  inner.threads = 1;  // parallel over cells instead
  const Options& opt = inner;
  return run_parallel(
      ncell, nthreads,
      [&](int i) {
        std::vector<double> xs(nt), o(nGS);
        for (int t = 0; t < nt; ++t) xs[t] = X[static_cast<size_t>(t) * ncell + i];
        int warn = 0;
        const int rc = phen(xs.data(), doy, nt, h, freq, lo, hi, o.data(), &warn, opt, false);
        if (rc == OK)
          for (int k = 0; k < nGS; ++k) out[static_cast<size_t>(k) * ncell + i] = o[k];
        return rc;
      },
      err_cell);
}

int extreme_ano_map(const double* X, int ncell, int nt, const double* doy, int h,
                    int ref_min, int ref_max, int ref_len, int ano_min, int ano_max,
                    int ano_len, double lo, double hi, int output, double rfd, int nthreads,
                    double* out, int* err_cell, const Options& opt_in) {
  const int alen = ano_max - ano_min + 1;
  const int nout = (output == O_BOTH) ? 2 * alen : alen;
  Options inner = opt_in;
  inner.threads = 1;
  const Options& opt = inner;
  return run_parallel(
      ncell, nthreads,
      [&](int i) {
        std::vector<double> xs(nt), o(std::max(nout, 1));
        for (int t = 0; t < nt; ++t) xs[t] = X[static_cast<size_t>(t) * ncell + i];
        int warn = 0, ol = 0;
        const int rc = extreme_anom(xs.data(), doy, nt, h, ref_min, ref_max, ref_len, ano_min,
                                    ano_max, ano_len, lo, hi, output, rfd, o.data(), &ol,
                                    &warn, opt);
        if (rc == OK)
          for (int k = 0; k < nout; ++k) out[static_cast<size_t>(k) * ncell + i] = o[k];
        return rc;
      },
      err_cell);
}

}  // namespace npp
