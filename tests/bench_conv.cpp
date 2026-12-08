// bench_conv.cpp — conv.hpp against the textbook radix-2 NTT with a precomputed twiddle table (the
// version most people write), plus the cost of the arbitrary-modulus and exact-integer paths.
// Build: clang++ -std=c++17 -O2 -I .. bench_conv.cpp -o bench_conv
#ifdef CONV_FAST
#endif
#include "conv3.hpp"

#include <chrono>
#include <cstdio>
#include <functional>
#include <random>

using namespace std;
using Clock = chrono::steady_clock;
static volatile long long SINK = 0;

static double ms_best3(const function<void()> &f){
    double best = 1e30;
    for (int r = 0; r < 3; r++) {
        auto t0 = Clock::now();
        f();
        auto t1 = Clock::now();
        best = min(best, double(chrono::duration_cast<chrono::nanoseconds>(t1 - t0).count()) / 1e6);
    }
    return best;
}

// ---- reference: radix-2 Cooley-Tukey with bit reversal and one precomputed twiddle table ----
namespace ref {
const u32 MOD = 998244353, G = 3;
inline u32 mul(u32 a, u32 b){ return u32(u64(a) * b % MOD); }
inline u32 pw(u32 a, u64 e){ u64 r = 1, b = a; while (e){ if (e & 1) r = r * b % MOD; b = b * b % MOD, e >>= 1; } return u32(r); }
static vector<u32> roots;
static int roots_n = 0;
static void build(int n){
    if (roots_n == n) return;
    roots_n = n, roots.assign(n, 1);
    u32 w = pw(G, (MOD - 1) / n);
    for (int i = 1; i < n; i++) roots[i] = mul(roots[i - 1], w);
}
static void ntt(vector<u32> &a, bool inv){
    int n = int(a.size());
    build(n);
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }
    const int mask = n - 1;
    for (int len = 2; len <= n; len <<= 1) {
        int half = len >> 1, stride = n / len;
        for (int i = 0; i < n; i += len)
            for (int j = 0; j < half; j++) {
                u32 t = inv ? roots[(n - j * stride) & mask] : roots[j * stride];
                u32 u = a[i + j], v = mul(a[i + j + half], t);
                u32 x = u + v;
                if (x >= MOD) x -= MOD;
                a[i + j] = x;
                a[i + j + half] = u >= v ? u - v : u + MOD - v;
            }
    }
    if (inv) {
        u32 ninv = pw(n, MOD - 2);
        for (u32 &x : a) x = mul(x, ninv);
    }
}
static vector<u32> convolution(const vector<u32> &a, const vector<u32> &b){
    int n = int(a.size()), m = int(b.size()), z = 1;
    while (z < n + m - 1) z <<= 1;
    vector<u32> fa(z), fb(z);
    copy(a.begin(), a.end(), fa.begin()), copy(b.begin(), b.end(), fb.begin());
    ntt(fa, false), ntt(fb, false);
    for (int i = 0; i < z; i++) fa[i] = mul(fa[i], fb[i]);
    ntt(fa, true);
    return vector<u32>(fa.begin(), fa.begin() + n + m - 1);
}
}  // namespace ref

#ifdef CONV_FAST
#define CORE_NAME "radix-2, cached twiddles"
#else
#define CORE_NAME "radix-2, short"
#endif

int main(){
    mt19937_64 rng(20261028ULL);
    printf("convolution modulo 998244353, two arrays of length n, best of 3\n");
    printf("  %8s %14s %14s %8s   %8s %10s\n", "n", CORE_NAME, "radix-2 + table", "speedup", "naive ms", "same out?");
    for (int k = 10; k <= 20; k++) {
        int n = 1 << k;
        vector<int> a(n), b(n);
        for (int &x : a) x = int(rng() % 998244353);
        for (int &x : b) x = int(rng() % 998244353);
        auto c1 = conv_arb(a, b, 998244353);
        vector<u32> ua(a.begin(), a.end()), ub(b.begin(), b.end());
        auto c2 = ref::convolution(ua, ub);
        bool same = c1.size() == c2.size();
        for (size_t i = 0; same && i < c1.size(); i++) same = u32(c1[i]) == c2[i];

        double t_ours = ms_best3([&] { SINK = conv_arb(a, b, 998244353)[n / 2]; });
        double t_ref = ms_best3([&] { SINK = ref::convolution(ua, ub)[n / 2]; });
        // naive only where it is survivable
        double t_naive = 0;
        if (k <= 12) {
            int h = 1 << (k / 2);
            vector<int> sa(a.begin(), a.begin() + h), sb(b.begin(), b.begin() + h);
            t_naive = ms_best3([&] { SINK = conv_arb(sa, sb, 998244353)[h]; });
        }
        if (k <= 12) printf("  %8d %11.3f ms %11.3f ms %8.2fx   %7.3f ms %10s\n", n, t_ours, t_ref, t_ref / t_ours, t_naive, same ? "yes" : "NO");
        else printf("  %8d %11.3f ms %11.3f ms %8.2fx   %8s %10s\n", n, t_ours, t_ref, t_ref / t_ours, "-", same ? "yes" : "NO");
    }

    printf("\nwhere the O(nm) fallback stops paying (both arrays length n)\n");
    for (int n : {16, 32, 48, 60, 61, 64, 128, 256}) {
        vector<int> a(n), b(n);
        for (int &x : a) x = int(rng() % 998244353);
        for (int &x : b) x = int(rng() % 998244353);
        double t = ms_best3([&] { for (int r = 0; r < 200; r++) SINK = conv_arb(a, b, 998244353)[n / 2]; }) / 200 * 1000;
        printf("  n = %4d: %7.2f us\n", n, t);
    }

    printf("\nzero test on indicator arrays (string matching), n = 2e5: is a coefficient zero?\n");
    {
        int n = 200000;
        vector<int> a(n), b(n);
        for (int &x : a) x = int(rng() % 4 == 0);
        for (int &x : b) x = int(rng() % 4 == 0);
        vector<long long> la(a.begin(), a.end()), lb(b.begin(), b.end());
        double t1 = ms_best3([&] { SINK = conv_arb(a, b, 998244353)[n / 2]; });
        double t2 = ms_best3([&] { SINK = conv_arb(a, b, 998244353)[n / 2] + conv_arb(a, b, 167772161)[n / 2]; });
        double t3 = ms_best3([&] { SINK = conv_ll(la, lb)[n / 2]; });
        printf("  one prime %6.1f ms | two primes, zero test %6.1f ms | conv_ll %6.1f ms\n", t1, t2, t3);
    }

    printf("\nthree-prime path and exact integers, best of 3\n");
    for (int k : {16, 17, 18}) {
        int n = 1 << k;
        vector<int> a(n), b(n);
        vector<long long> la(n), lb(n);
        for (int i = 0; i < n; i++) a[i] = int(rng() % 1000000007), b[i] = int(rng() % 1000000007);
        for (int i = 0; i < n; i++) la[i] = (long long)(rng() % 2001) - 1000, lb[i] = (long long)(rng() % 2001) - 1000;  // conv_ll needs the result to fit in long long
        double t_friend = ms_best3([&] { SINK = conv_arb(a, b, 998244353)[n / 2]; });
        double t_arb = ms_best3([&] { SINK = conv_arb(a, b, 1000000007)[n / 2]; });
        double t_ll = ms_best3([&] { SINK = conv_ll(la, lb)[n / 2]; });
        printf("  n = 2^%-2d  friendly %7.1f ms | conv_arb(1e9+7) %7.1f ms (%.2fx) | conv_ll %7.1f ms (%.2fx)\n",
               k, t_friend, t_arb, t_arb / t_friend, t_ll, t_ll / t_friend);
    }
    printf("\nchecksum %lld\n", (long long)SINK);
    return 0;
}
