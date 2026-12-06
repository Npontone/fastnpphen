// Stage timing harness: includes the core translation unit to reach internals.
#include "../src/npphen_core.cpp"
#include <chrono>
using namespace npp;
static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int main() {
  FILE* f = fopen("cases.bin", "rb"); int nc; fread(&nc, 4, 1, f);
  for (int c = 0; c < nc; ++c) {
    int n; double rge[2]; fread(&n, 4, 1, f); fread(rge, 8, 2, f);
    std::vector<double> a(n), b(n); fread(a.data(), 8, n, f); fread(b.data(), 8, n, f);
    const int K = 10; double t0 = now(); M2 H;
    for (int k = 0; k < K; ++k) H = hpi_impl(a.data(), b.data(), n);
    double t1 = now(); H.m12 = H.m21;
    std::vector<double> est(NDOY * NVAL); int w = 0; Options o; Options of; of.fast_exp = true;
    for (int k = 0; k < K; ++k) kde_impl(a.data(), b.data(), n, H, rge[0], rge[1], est.data(), &w, o);
    double t2 = now();
    for (int k = 0; k < K; ++k) kde_impl(a.data(), b.data(), n, H, rge[0], rge[1], est.data(), &w, of);
    double t3 = now();
    M2 Hs = sqrtm_sym(H);
    printf("case %d n=%4d  hpi %6.2f ms  kde %6.2f ms  kde(fast_exp) %6.2f ms   sqrtH=(%.1f, %.1f)  lambda=%.1f\n", c, n, (t1-t0)/K, (t2-t1)/K, (t3-t2)/K, Hs.m11, Hs.m22, lambda_max(H));
  }
}
