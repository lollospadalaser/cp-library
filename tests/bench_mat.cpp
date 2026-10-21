// bench_mat.cpp — mat.hpp cost per matrix multiply: the library's compile-time size vs the
// runtime-size vector designs that were rejected (fresh output vs reused output buffer).
// Best of 5 rounds each. Build: clang++ -std=c++17 -O2 -I .. bench_mat.cpp -o bench_mat
#include "mat.hpp"

#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <vector>

using Z = mint<1000000007>;
using Clock = std::chrono::steady_clock;
static volatile long long SINK = 0;

struct VecMat {
    int n;
    std::vector<Z> a;

    VecMat(int n) : n(n), a(n * n) {}
    static VecMat mul(const VecMat &x, const VecMat &y) {
        VecMat c(x.n);
        for (int i = 0; i < x.n; i++)
            for (int k = 0; k < x.n; k++) {
                Z t = x.a[i * x.n + k];
                for (int j = 0; j < x.n; j++) c.a[i * x.n + j] += t * y.a[k * x.n + j];
            }
        return c;
    }
    static void mul_into(VecMat &c, const VecMat &x, const VecMat &y) {
        std::fill(c.a.begin(), c.a.end(), Z(0));
        for (int i = 0; i < x.n; i++)
            for (int k = 0; k < x.n; k++) {
                Z t = x.a[i * x.n + k];
                for (int j = 0; j < x.n; j++) c.a[i * x.n + j] += t * y.a[k * x.n + j];
            }
    }
};

static std::mt19937_64 RNG(20261019ULL);
static Z rv() { return Z(RNG() % 1000000007ULL); }

template <int N> static double fixed_ns(long long it) {
    Mat<N> x, y;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) x[i][j] = rv(), y[i][j] = rv();
    double best = 1e30;
    for (int r = 0; r < 5; r++) {
        auto t0 = Clock::now();
        for (long long i = 0; i < it; i++) x *= y;
        auto t1 = Clock::now();
        SINK = x[0][0].val();
        best = std::min(best, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / (double)it);
    }
    return best;
}

static double vec_ns(long long it, int n, bool reuse) {
    VecMat x(n), y(n), c(n);
    for (int i = 0; i < n * n; i++) x.a[i] = rv(), y.a[i] = rv();
    double best = 1e30;
    for (int r = 0; r < 5; r++) {
        auto t0 = Clock::now();
        if (reuse) { for (long long i = 0; i < it; i++) VecMat::mul_into(c, x, y), x.a.swap(c.a); }
        else { for (long long i = 0; i < it; i++) x = VecMat::mul(x, y); }
        auto t1 = Clock::now();
        SINK = x.a[0].val();
        best = std::min(best, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / (double)it);
    }
    return best;
}

int main() {
    std::printf("element mint<1e9+7>, best of 5 rounds, ns per matrix multiply\n");
    std::printf("  %-6s %14s %16s %16s\n", "N", "Mat<N> (lib)", "vector+alloc", "vector reused");
    const int ns[] = {2, 3, 4, 8, 16};
    for (int n : ns) {
        long long it = n <= 4 ? 3000000 : (n <= 8 ? 600000 : 80000);
        double f = 0, va = 0, vr = 0;
        if (n == 2) f = fixed_ns<2>(it);
        else if (n == 3) f = fixed_ns<3>(it);
        else if (n == 4) f = fixed_ns<4>(it);
        else if (n == 8) f = fixed_ns<8>(it);
        else f = fixed_ns<16>(it);
        va = vec_ns(it, n, false);
        vr = vec_ns(it, n, true);
        std::printf("  %-6d %14.2f %16.2f %16.2f\n", n, f, va, vr);
    }

    std::printf("\ncontest cost: one A.pow(k) with k ~ 1e18 (about 60 multiplies)\n");
    for (int n : {2, 3, 4}) {
        double us = 0;
        if (n == 2) {
            Mat<2> x; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) x[i][j] = rv();
            auto t0 = Clock::now();
            for (int i = 0; i < 200000; i++) SINK = x.pow(1000000000000000000LL)[0][1].val();
            auto t1 = Clock::now();
            us = (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / 200000.0 / 1000.0;
        } else if (n == 3) {
            Mat<3> x; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) x[i][j] = rv();
            auto t0 = Clock::now();
            for (int i = 0; i < 100000; i++) SINK = x.pow(1000000000000000000LL)[0][1].val();
            auto t1 = Clock::now();
            us = (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / 100000.0 / 1000.0;
        } else {
            Mat<4> x; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) x[i][j] = rv();
            auto t0 = Clock::now();
            for (int i = 0; i < 50000; i++) SINK = x.pow(1000000000000000000LL)[0][1].val();
            auto t1 = Clock::now();
            us = (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / 50000.0 / 1000.0;
        }
        std::printf("  Mat<%d>::pow(1e18)  %8.2f us\n", n, us);
    }

    std::printf("\nchecksum %lld\n", (long long)SINK);
    return 0;
}
