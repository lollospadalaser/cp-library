// bench_mod.cpp — mint.hpp cost per operation: the shipped compile-time modulus vs a raw 64-bit
// % baseline vs Montgomery multiplication. Same op counts, checksum printed.
// Build: clang++ -std=c++17 -O2 -I .. bench_mod.cpp -o bench_mod
#include "mint.hpp"

#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <vector>

using Clock = std::chrono::steady_clock;

static std::mt19937_64 RNG(20261018ULL);
static volatile unsigned long long SINK = 0;

static double ns_per(std::function<void()> f, long long n){
    auto t0 = Clock::now();
    f();
    auto t1 = Clock::now();
    return (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / (double)n;
}

struct Raw64 {
    static inline ull M = 1000000007;
    ull x;
    Raw64(ull v = 0) : x(v % M){}
    static Raw64 mul(Raw64 a, Raw64 b){ return Raw64(a.x * b.x % M); }
};

struct Mont {
    static inline ui P = 1000000007, P2 = 2 * 1000000007, MC = 0, RR = 0;
    ui x;
    static ui exgcd(ui a, ui m){
        long long x0 = 0, x1 = 1, b = m, c = a % m;
        while (c) {
            long long t = b / c, nb = c, nc = b - t * c, nx = x0 - t * x1;
            b = nb, c = nc, x0 = x1, x1 = nx;
        }
        return (ui)((x0 % m + m) % m);
    }
    static void set_mod(ui m){
        P = m, P2 = 2 * m;
        MC = (ui)((ull(m) * exgcd((ui)((ull(1) << 32) % m), m) - 1) / m);
        ull r = (ull(1) << 32) % m;
        RR = (ui)(r * r % m);
    }
    static ui mult(ui a, ui b){
        ull t = (ull)a * b;
        ull k = (ui)t * (ull)MC;
        return (ui)((t + k * P) >> 32);
    }
    static Mont mul(Mont a, Mont b){ Mont r; r.x = mult(a.x, b.x); return r; }
};

int main(){
    const long long N = 20000000;
    const long long NI = 1000000;
    const ui M = 1000000007;

    using Zs = mint<1000000007>;

    std::vector<ui> v(N), w(N);
    for (long long i = 0; i < N; i++) v[i] = (ui)(RNG() % M), w[i] = (ui)(RNG() % M);

    std::vector<Zs> sa(N), sb(N);
    for (long long i = 0; i < N; i++) sa[i] = Zs(v[i]), sb[i] = Zs(w[i]);

    std::printf("mint<1000000007>  add   %7.3f ns/op\n", ns_per([&] {
        Zs acc;
        for (long long i = 0; i < N; i++) acc = sa[i] + acc;
        SINK = acc.val();
    }, N));
    std::printf("mint<1000000007>  sub   %7.3f ns/op\n", ns_per([&] {
        Zs acc;
        for (long long i = 0; i < N; i++) acc = sa[i] - acc;
        SINK = acc.val();
    }, N));
    std::printf("mint<1000000007>  mul   %7.3f ns/op\n", ns_per([&] {
        Zs acc(1);
        for (long long i = 0; i < N; i++) acc *= sa[i];
        SINK = acc.val();
    }, N));
    std::printf("mint<1000000007>  div   %7.3f ns/op\n", ns_per([&] {
        Zs acc(1);
        for (long long i = 0; i < NI; i++) acc *= sa[i].inv();
        SINK = acc.val();
    }, NI));
    std::printf("mint<998244353>   mul   %7.3f ns/op\n", ns_per([&] {
        mint<998244353> acc(1);
        for (long long i = 0; i < N; i++) acc *= mint<998244353>(v[i]);
        SINK = acc.val();
    }, N));

    std::printf("raw ull %% (runtime mod) mul %7.3f ns/op\n", ns_per([&] {
        Raw64 acc(1);
        for (long long i = 0; i < N; i++) acc = Raw64::mul(acc, Raw64(v[i]));
        SINK = acc.x;
    }, N));

    Mont::set_mod(M);
    std::vector<Mont> ma(N), mb(N);
    for (long long i = 0; i < N; i++) ma[i].x = (ui)Mont::mult(v[i], Mont::RR), mb[i].x = (ui)Mont::mult(w[i], Mont::RR);
    std::printf("Montgomery        mul   %7.3f ns/op\n", ns_per([&] {
        Mont acc = ma[0];
        for (long long i = 0; i < N; i++) acc = Mont::mul(acc, mb[i]);
        SINK = acc.x;
    }, N));
    std::printf("Montgomery        to/from int %7.3f ns/op\n", ns_per([&] {
        ui acc = 1;
        for (long long i = 0; i < N; i++) acc = Mont::mult(Mont::mult(acc, v[i]), 1u);
        SINK = acc;
    }, N));

    std::printf("\ncontest load: 2e6 multiplies + 2e5 inverses\n");
    std::printf("  mint<1000000007> %.1f ms\n", [&] {
        auto t0 = Clock::now();
        Zs acc(1);
        for (int i = 0; i < 2000000; i++) acc *= sa[i];
        for (int i = 0; i < 200000; i++) acc *= sa[i].inv();
        SINK = acc.val();
        return std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - t0).count() / 1000.0;
    }());

    std::printf("\nchecksum %llu\n", (unsigned long long)SINK);
    return 0;
}
