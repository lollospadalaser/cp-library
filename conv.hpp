#pragma once
// conv.hpp — contest edition, SHORT. Convolution (polynomial multiplication) modulo a friendly prime.
//   Friendly = 2^k divides P-1 with 2^k >= |a| + |b| - 1. 998244353 = 119*2^23 + 1 (up to 2^23),
//   167772161, 469762049, 754974721, 1004535809 also work; 1e9+7 does NOT — that is conv3.hpp.
//   e.g.  auto c = conv(a, b, 998244353);     // vector<int>,   4 13 22 15 for {1,2,3} * {4,5}
//         auto c = conv(a, b);               // vector<mint<998244353>>
// Radix-2 with bit reversal, the textbook version. conv_fast.hpp is the same algorithm with a radix-4
// butterfly and no permutation: 1.9x faster at n = 2^20, 4x the length. Both give the same answers.
#include <algorithm>
#include <cassert>
#include <vector>
#include "mint.hpp"
using namespace std;

#define CONV_CORE_LOADED 1

inline u32 pw(u32 a, u64 e, u32 m) {
    u64 r = 1, b = a;
    while (e) { if (e & 1) r = r * b % m; b = b * b % m, e >>= 1; }
    return u32(r);
}

template <u32 MOD>
static void ntt(vector<u32> &a) {                    // forward transform, twiddles cached per size
    int n = int(a.size());
    static vector<u32> rt;
    if (int(rt.size()) != n) {
        rt.assign(n, 1);
        u32 g = 2;
        while (pw(g, (MOD - 1) / 2, MOD) == 1) g++;  // order of g keeps the full 2-part
        u32 w = pw(g, (MOD - 1) / n, MOD);
        for (int i = 1; i < n; i++) rt[i] = u32(u64(rt[i - 1]) * w % MOD);
    }
    for (int i = 1, j = 0; i < n; i++) {             // bit-reversal permutation
        int b = n >> 1;
        for (; j & b; b >>= 1) j ^= b;
        j ^= b;
        if (i < j) swap(a[i], a[j]);
    }
    for (int k = 1; k < n; k <<= 1)
        for (int i = 0; i < n; i += k << 1)
            for (int j = 0; j < k; j++) {
                u32 u = a[i + j], v = u32(u64(a[i + j + k]) * rt[j * (n / (k << 1))] % MOD);
                u32 s = u + v;
                a[i + j] = s >= MOD ? s - MOD : s;
                a[i + j + k] = u >= v ? u - v : u + MOD - v;
            }
}

template <u32 MOD>
vector<u32> conv_raw(vector<u32> a, vector<u32> b) {
    int n = int(a.size()), m = int(b.size());
    if (!n || !m) return {};
    if (min(n, m) <= 60) {                           // the transform stops paying below here
        vector<u32> c(n + m - 1);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) c[i + j] = u32((c[i + j] + u64(a[i]) * b[j]) % MOD);
        return c;
    }
    int z = 1 << (32 - __builtin_clz(unsigned(n + m - 2)));       // next power of two >= n+m-1
    assert(z <= (1 << __builtin_ctz(MOD - 1)) && "conv: size too large for this modulus");
    a.resize(z), b.resize(z);
    ntt<MOD>(a), ntt<MOD>(b);
    for (int i = 0; i < z; i++) a[i] = u32(u64(a[i]) * b[i] % MOD);
    reverse(1 + a.begin(), a.end());                 // inverse = reverse, forward, scale
    ntt<MOD>(a);
    u32 iz = pw(u32(z), MOD - 2, MOD);
    a.resize(n + m - 1);
    for (u32 &x : a) x = u32(u64(x) * iz % MOD);
    return a;
}

inline vector<int> conv(const vector<int> &a, const vector<int> &b, int mod) {
    vector<u32> x(a.size()), y(b.size());
    for (size_t i = 0; i < a.size(); i++) x[i] = u32(a[i] % mod < 0 ? a[i] % mod + mod : a[i] % mod);
    for (size_t i = 0; i < b.size(); i++) y[i] = u32(b[i] % mod < 0 ? b[i] % mod + mod : b[i] % mod);
    vector<u32> c;
    switch (mod) {                                   // a compile-time modulus is 1.7x faster
        case 998244353: c = conv_raw<998244353>(x, y); break;
        case 167772161: c = conv_raw<167772161>(x, y); break;
        case 469762049: c = conv_raw<469762049>(x, y); break;
        case 754974721: c = conv_raw<754974721>(x, y); break;
        case 1004535809: c = conv_raw<1004535809>(x, y); break;
        // anything else: call conv_raw<mod>(a, b) yourself (the modulus has to be a template
        // argument), or use conv_fast.hpp, which also takes it at runtime.
        default: abort();
    }
    return vector<int>(c.begin(), c.end());
}

template <int P>
vector<mint<P>> conv(const vector<mint<P>> &a, const vector<mint<P>> &b) {
    vector<u32> x(a.size()), y(b.size());
    for (size_t i = 0; i < a.size(); i++) x[i] = a[i].x;
    for (size_t i = 0; i < b.size(); i++) y[i] = b[i].x;
    auto c = conv_raw<u32(P)>(x, y);
    vector<mint<P>> r(c.size());
    for (size_t i = 0; i < c.size(); i++) r[i] = mint<P>::raw(c[i]);
    return r;
}
