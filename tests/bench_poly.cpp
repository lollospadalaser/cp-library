// bench_poly.cpp — cost of each polynomial operation, and Bostan–Mori against matrix power.
// Build: clang++ -std=c++17 -O2 -I .. bench_poly.cpp -o bench_poly
//        add -DUSE_FAST_CORE to measure the radix-4 convolution under it instead of the radix-2 one.
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

#ifdef USE_FAST_CORE
#include "conv_fast.hpp"
#endif
#include "poly.hpp"
#include "poly_extra.hpp"

using namespace std;
using Clock = chrono::steady_clock;
using Z = mint<998244353>;
static volatile long long SINK = 0;

static double ms_best3(const function<void()> &f) {
    double best = 1e30;
    for (int r = 0; r < 3; r++) {
        auto t0 = Clock::now();
        f();
        auto t1 = Clock::now();
        best = min(best, double(chrono::duration_cast<chrono::nanoseconds>(t1 - t0).count()) / 1e6);
    }
    return best;
}

int main() {
    mt19937_64 rng(20261029ULL);
    printf("polynomial operations, mod 998244353, best of 3\n");
    printf("  %10s %10s %10s %10s %10s %10s\n", "n", "inv ms", "ln ms", "exp ms", "sqrt ms", "pow(1e18) ms");
    for (int n : {1024, 16384, 131072, 524288}) {
        poly<998244353> a(64), e(64), s(64);
        for (auto &x : a) x = Z((long long)(rng() % 998244353));
        a[0] = Z(1);
        for (size_t i = 0; i < e.size(); i++) e[i] = Z(i == 0 ? 0 : (long long)(rng() % 998244353));
        s = a;
        s[0] = Z(1);
        double ti = ms_best3([&] { SINK = poly_inv(a, n)[n / 2].val(); });
        double tl = ms_best3([&] { SINK = poly_ln(a, n)[n / 2].val(); });
        double te = ms_best3([&] { SINK = poly_exp(e, n)[n / 2].val(); });
        double ts = ms_best3([&] { SINK = poly_sqrt(vector<mint<998244353>>(s), n)[n / 2].val(); });
        double tp = ms_best3([&] { SINK = poly_pow(a, 1000000000000000000LL, n)[n / 2].val(); });
        printf("  %10d %10.2f %10.2f %10.2f %10.2f %10.2f\n", n, ti, tl, te, ts, tp);
    }

    // Bostan–Mori against matrix power on the same recurrence
    printf("\nk-th term of a linear recurrence of order d, k = 10^18\n");
    printf("  %6s %14s %14s %8s\n", "d", "bostan_mori ms", "matrix power ms", "speedup");
    for (int d : {16, 32, 64}) {
        poly<998244353> q(d + 1), p(d);
        q[0] = Z(1);
        for (int i = 1; i <= d; i++) q[i] = Z((long long)(rng() % 100));
        for (auto &x : p) x = Z((long long)(rng() % 100));
        long long K = 1000000000000000000LL;
        double tb = ms_best3([&] { SINK = bostan_mori(p, q, K).val(); });
        // matrix power: companion matrix, O(d^3 log K)
        vector<vector<Z>> M(d, vector<Z>(d));
        for (int i = 0; i + 1 < d; i++) M[i][i + 1] = Z(1);
        for (int i = 0; i < d; i++) M[d - 1][i] = -q[d - i];
        auto mul = [&](const vector<vector<Z>> &A, const vector<vector<Z>> &B) {
            vector<vector<Z>> C(d, vector<Z>(d));
            for (int i = 0; i < d; i++)
                for (int k = 0; k < d; k++) {
                    if (A[i][k] == Z(0)) continue;
                    for (int j = 0; j < d; j++) C[i][j] += A[i][k] * B[k][j];
                }
            return C;
        };
        double tm = ms_best3([&] {
            auto R = M, B2 = M;
            for (long long e = K - 1; e > 0; e >>= 1) {
                if (e & 1) R = mul(R, B2);
                B2 = mul(B2, B2);
            }
            SINK = R[0][0].val();
        });
        printf("  %6d %14.3f %14.3f %8.0fx\n", d, tb, tm, tm / tb);
    }
    printf("\nchecksum %lld\n", (long long)SINK);
    return 0;
}
