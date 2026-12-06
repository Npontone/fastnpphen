#include "../src/npphen_core.cpp"
#include <chrono>
using namespace npp;
static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int main() {
  for (int L2 : {40, 120, 499}) {
    int L1 = 364, M1 = 365, M2 = 500, N1 = 2*L1-1, N2 = 2*L2-1;
    std::vector<double> K(N1*N2, 1e-3), cnt(M1*M2, 0.0), out(M1*M2);
    for (int i = 0; i < 3000; ++i) cnt[(i*7919) % (M1*M2)] = 1.0;
    conv_fft(K, L1, L2, cnt, M1, M2, 0, 0, out.data());
    double t0 = now(); for (int k = 0; k < 10; ++k) conv_fft(K, L1, L2, cnt, M1, M2, 0, 0, out.data()); double t1 = now();
    size_t P1 = pocketfft::detail::util::good_size_real(M1+N1-1), P2 = pocketfft::detail::util::good_size_real(M2+N2-1);
    printf("L2=%3d  P=%zux%zu  conv_fft %.2f ms\n", L2, P1, P2, (t1-t0)/10);
  }
}
