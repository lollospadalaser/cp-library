#pragma once
// conv.hpp — contest edition. Convolution (polynomial multiplication) modulo a prime P.
//   Needs: P prime, and 2^k | P - 1 with 2^k >= |a| + |b| - 1.  998244353 = 119*2^23 + 1 allows
//   sizes up to 2^23 = 8388608; 167772161, 469762049, 1004535809 also work. 1e9+7 does NOT
//   (1e9+6 = 2*500000003, no root of unity past size 2) — use conv3.hpp for that.
//   e.g.  vector<mint<998244353>> a(n), b(m);  auto c = conv(a, b);
//         auto c = conv(vector<int>{1,2,3}, vector<int>{4,5}, 998244353);   // 4 13 22 15
// Radix-4 butterfly, no bit-reversal table, modulus as a template parameter: a compile-time modulus
// turns every "% mod" into a multiply-shift and is 1.7x faster than the same code with a runtime one.
// Everything else: see README.md.
#include <cassert>
#include <vector>
#include "mint.hpp"
using namespace std;

// Number-theoretic transform. MOD = 0 means "the modulus is only known at runtime" (slower, and the
// fallback for primes nobody hardcodes); any other MOD is baked in and the compiler optimises the
// reductions. Tables are rebuilt per call (~100 ns; transforms cost milliseconds).
template <u32 MOD = 0>
struct NTT {
    u32 mod, g = 2;
    int rank2;                                   // 2^rank2 | mod - 1
    u32 root[31], iroot[31], rate2[31], irate2[31], rate3[31], irate3[31];

    explicit NTT(u32 m = MOD) : mod(MOD ? MOD : m), rank2(__builtin_ctz(mod - 1)) {
        assert(2 <= mod && mod < (1u << 31));
        if (rank2) while (pwr(g, (mod - 1) >> 1) == 1) g++;    // order of g keeps the full 2-part
        root[rank2] = pwr(g, (mod - 1) >> rank2);
        iroot[rank2] = pwr(root[rank2], mod - 2);
        for (int i = rank2 - 1; i >= 0; i--) {
            root[i] = red(u64(root[i + 1]) * root[i + 1]);
            iroot[i] = red(u64(iroot[i + 1]) * iroot[i + 1]);
        }
        u32 prod = 1, iprod = 1;
        for (int i = 0; i <= rank2 - 2; i++) {
            rate2[i] = red(u64(root[i + 2]) * prod), irate2[i] = red(u64(iroot[i + 2]) * iprod);
            prod = red(u64(prod) * iroot[i + 2]), iprod = red(u64(iprod) * root[i + 2]);
        }
        prod = iprod = 1;
        for (int i = 0; i <= rank2 - 3; i++) {
            rate3[i] = red(u64(root[i + 3]) * prod), irate3[i] = red(u64(iroot[i + 3]) * iprod);
            prod = red(u64(prod) * iroot[i + 3]), iprod = red(u64(iprod) * root[i + 3]);
        }
    }
    u32 red(u64 x) const {                                                 // the whole speed difference
        if constexpr (MOD) return u32(x % MOD);
        else return u32(x % mod);
    }
    u32 pwr(u32 a, u32 e) const {
        u64 r = 1, b = a;
        while (e) { if (e & 1) r = r * b % mod; b = b * b % mod, e >>= 1; }
        return u32(r);
    }

    void dft(vector<u32> &a) const {                       // forward, decimation in frequency
        int n = int(a.size()), h = __builtin_ctz(n), len = 0;
        while (len < h) {
            if (h - len == 1) {
                int p = 1 << (h - len - 1);
                u32 rot = 1;
                for (int s = 0; s < (1 << len); s++) {
                    int off = s << (h - len);
                    for (int i = 0; i < p; i++) {
                        u32 l = a[i + off], r = red(u64(a[i + off + p]) * rot);
                        a[i + off] = l + r < mod ? l + r : l + r - mod;
                        a[i + off + p] = l >= r ? l - r : l + mod - r;
                    }
                    if (s + 1 != (1 << len)) rot = red(u64(rot) * rate2[__builtin_ctz(~u32(s))]);
                }
                len++;
            } else {
                int p = 1 << (h - len - 2);
                u32 rot = 1, imag = root[2];
                for (int s = 0; s < (1 << len); s++) {
                    u32 rot2 = red(u64(rot) * rot), rot3 = red(u64(rot2) * rot);
                    int off = s << (h - len);
                    for (int i = 0; i < p; i++) {
                        u64 mod2 = u64(mod) * mod;
                        u64 a0 = a[i + off];
                        u64 a1 = u64(a[i + off + p]) * rot;
                        u64 a2 = u64(a[i + off + 2 * p]) * rot2;
                        u64 a3 = u64(a[i + off + 3 * p]) * rot3;
                        u64 a1na3imag = u64(red(a1 + mod2 - a3)) * imag;
                        u64 na2 = mod2 - a2;
                        a[i + off] = red(a0 + a2 + a1 + a3);
                        a[i + off + p] = red(a0 + a2 + (2 * mod2 - (a1 + a3)));
                        a[i + off + 2 * p] = red(a0 + na2 + a1na3imag);
                        a[i + off + 3 * p] = red(a0 + na2 + (mod2 - a1na3imag));
                    }
                    if (s + 1 != (1 << len)) rot = red(u64(rot) * rate3[__builtin_ctz(~u32(s))]);
                }
                len += 2;
            }
        }
    }

    void dft_inv(vector<u32> &a) const {                    // inverse, decimation in time
        int n = int(a.size()), h = __builtin_ctz(n), len = h;
        while (len) {
            if (len == 1) {
                int p = 1 << (h - len);
                u32 irot = 1;
                for (int s = 0; s < (1 << (len - 1)); s++) {
                    int off = s << (h - len + 1);
                    for (int i = 0; i < p; i++) {
                        u32 l = a[i + off], r = a[i + off + p];
                        a[i + off] = l + r < mod ? l + r : l + r - mod;
                        a[i + off + p] = red(u64(l + mod - r) * irot);
                    }
                    if (s + 1 != (1 << (len - 1))) irot = red(u64(irot) * irate2[__builtin_ctz(~u32(s))]);
                }
                len--;
            } else {
                int p = 1 << (h - len);
                u32 irot = 1, iimag = iroot[2];
                for (int s = 0; s < (1 << (len - 2)); s++) {
                    u32 irot2 = red(u64(irot) * irot), irot3 = red(u64(irot2) * irot);
                    int off = s << (h - len + 2);
                    for (int i = 0; i < p; i++) {
                        u64 a0 = a[i + off], a1 = a[i + off + p], a2 = a[i + off + 2 * p], a3 = a[i + off + 3 * p];
                        u64 a2na3iimag = u64(red(mod + a2 - a3)) * iimag % mod;
                        a[i + off] = red(a0 + a1 + a2 + a3);
                        a[i + off + p] = red(u64(a0 + (mod - a1) + a2na3iimag) * irot);
                        a[i + off + 2 * p] = red(u64(a0 + a1 + (mod - a2) + (mod - a3)) * irot2);
                        a[i + off + 3 * p] = red(u64(a0 + (mod - a1) + (mod - a2na3iimag)) * irot3);
                    }
                    if (s + 1 != (1 << (len - 2))) irot = red(u64(irot) * irate3[__builtin_ctz(~u32(s))]);
                }
                len -= 2;
            }
        }
    }
};

// Core: convolution of two reduced u32 arrays. MOD = 0 takes the modulus from the argument.
// Falls back to O(nm) below 60, which is where the transform stops paying for itself.
template <u32 MOD = 0>
inline vector<u32> conv_raw(const vector<u32> &a, const vector<u32> &b, u32 mod = MOD) {
    if constexpr (!MOD) assert(mod != 0);
    int n = int(a.size()), m = int(b.size());
    if (!n || !m) return {};
    if (min(n, m) <= 60) {
        vector<u32> c(n + m - 1);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) c[i + j] = u32((c[i + j] + u64(a[i]) * b[j]) % mod);
        return c;
    }
    int z = 1 << (32 - __builtin_clz(unsigned(n + m - 2)));        // next power of two >= n+m-1
    NTT<MOD> t(mod);
    assert(z <= (1 << t.rank2) && "conv: size too large for this modulus");
    vector<u32> fa(a), fb(b);
    fa.resize(z), fb.resize(z);
    t.dft(fa), t.dft(fb);
    for (int i = 0; i < z; i++) fa[i] = t.red(u64(fa[i]) * fb[i]);
    t.dft_inv(fa);
    u32 iz = t.pwr(u32(z % mod), mod - 2);
    fa.resize(n + m - 1);
    for (u32 &x : fa) x = t.red(u64(x) * iz);
    return fa;
}

// Convolution of two int arrays. The five primes below get a compile-time fast path; any other
// friendly prime (2^20 | mod - 1) still works through the runtime fallback.
inline vector<int> conv(const vector<int> &a, const vector<int> &b, int mod) {
    vector<u32> x(a.size()), y(b.size());
    for (size_t i = 0; i < a.size(); i++) x[i] = u32(a[i] % mod < 0 ? a[i] % mod + mod : a[i] % mod);
    for (size_t i = 0; i < b.size(); i++) y[i] = u32(b[i] % mod < 0 ? b[i] % mod + mod : b[i] % mod);
    vector<u32> c;
    switch (mod) {
        case 998244353: c = conv_raw<998244353>(x, y); break;
        case 167772161: c = conv_raw<167772161>(x, y); break;
        case 469762049: c = conv_raw<469762049>(x, y); break;
        case 754974721: c = conv_raw<754974721>(x, y); break;
        case 1004535809: c = conv_raw<1004535809>(x, y); break;
        default: c = conv_raw<0>(x, y, u32(mod)); break;
    }
    return vector<int>(c.begin(), c.end());
}

// Same for mint<P>: conv<mint<998244353>> is the atcoder::convolution<mint> you know.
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
