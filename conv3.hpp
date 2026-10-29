#pragma once
// conv3.hpp — convolution when the modulus is NOT friendly, plus exact integer convolution.
//   conv_arb(a, b, mod): any prime mod (1e9+7, 1e9+9, a modulus read from input, ...). Runs three
//     NTTs under 998244353, 167772161, 469762049 and rebuilds each coefficient with CRT.
//     Needs   |coefficient| < 3.9e25 (the CRT modulus / 2: with inputs in [-1e9, 1e9] that is
//     min(|a|,|b|) up to ~10^7) and   |a| + |b| - 1 <= 2^23.
//     Negative coefficients are handled: the CRT residue is mapped back into (-total/2, total/2].
//   conv_ll(a, b): exact integer convolution, no modulus; every result coefficient must fit in a
//     long long (asserts otherwise). Use it to multiply big integers given as digit arrays.
//   e.g.  auto c = conv_arb(a, b, 1000000007);      // a, b are vector<int>
//         auto d = conv_ll(x, y);                   // x, y are vector<long long>
// Three times the work of conv(): only pay for it when the modulus forces you to.
#include <cstdlib>
#ifndef CONV_CORE_LOADED
#include "conv.hpp"                                  // or conv_fast.hpp: include it before this one
#endif

struct Garner {                                  // rebuild one exact coefficient from three residues
    static const u32 P1 = 998244353, P2 = 167772161, P3 = 469762049;   // 2^23, 2^25, 2^26
    u32 i12, i012;                               // P1^-1 mod P2, (P1*P2)^-1 mod P3

    Garner() {
        i12 = pw(Garner::P1 % P2, P2 - 2, P2);
        i012 = pw(u32(u64(P1 % P3) * (P2 % P3) % P3), P3 - 2, P3);
    }
    __int128 operator()(u32 r1, u32 r2, u32 r3) const {
        u64 t1 = u64((r2 + P2 - r1 % P2) % P2) * i12 % P2;
        __int128 x12 = (__int128)r1 + (__int128)P1 * t1;                    // exact, mod P1*P2
        u64 t2 = u64(u32((r3 + P3 - u32(x12 % P3)) % P3)) * i012 % P3;
        return x12 + (__int128)P1 * P2 * t2;                                // exact, mod P1*P2*P3
    }
    static __int128 total() { return (__int128)P1 * P2 * P3; }              // the modulus of the CRT
    // The CRT answers a residue in [0, total); a convolution can be negative, so map it back into
    // (-total/2, total/2]. Without this, every negative coefficient comes back as ~1e26.
    static __int128 centered(__int128 v) { return v > total() / 2 ? v - total() : v; }
};

namespace conv_detail {
// values -> residues modulo the three NTT primes (sign-correct)
inline void residues(const vector<long long> &v, vector<u32> &r1, vector<u32> &r2, vector<u32> &r3) {
    r1.assign(v.size(), 0), r2.assign(v.size(), 0), r3.assign(v.size(), 0);
    for (size_t i = 0; i < v.size(); i++) {
        long long x = v[i];
        long long a = x % (long long)Garner::P1, b = x % (long long)Garner::P2, c = x % (long long)Garner::P3;
        r1[i] = u32(a < 0 ? a + Garner::P1 : a);
        r2[i] = u32(b < 0 ? b + Garner::P2 : b);
        r3[i] = u32(c < 0 ? c + Garner::P3 : c);
    }
}
}  // namespace conv_detail

// Convolution modulo any prime up to 2e9, friendly or not. Takes the modulus as long long so that a
// bigger one (2^61-1, 1e18+7, ...) is REFUSED instead of silently truncating to int and computing
// garbage: pass such moduli nowhere — either the answer fits in a long long (use conv_ll and reduce
// yourself) or you need a 64-bit NTT, which is a different implementation.
inline vector<int> conv_arb(const vector<int> &a, const vector<int> &b, long long mod64) {
    if (a.empty() || b.empty()) return {};
    // survives -DNDEBUG on purpose: a wrong modulus gives wrong answers, not a crash
    if (mod64 < 2 || mod64 > 2000000000) abort();     // and mod must be prime
    const int mod = int(mod64);
    if (mod == 998244353 || mod == 167772161 || mod == 469762049 || mod == 754974721 || mod == 1004535809)
        return conv(a, b, mod);                                               // friendly: one NTT, no CRT
    vector<long long> x(a.begin(), a.end()), y(b.begin(), b.end());
    vector<u32> a1, a2, a3, b1, b2, b3;
    conv_detail::residues(x, a1, a2, a3);
    conv_detail::residues(y, b1, b2, b3);
    auto c1 = conv_raw<Garner::P1>(a1, b1);
    auto c2 = conv_raw<Garner::P2>(a2, b2);
    auto c3 = conv_raw<Garner::P3>(a3, b3);
    Garner gar;
    vector<int> out(c1.size());
    for (size_t i = 0; i < c1.size(); i++) {
        __int128 v = Garner::centered(gar(c1[i], c2[i], c3[i]));
        long long r = (long long)(v % mod);
        out[i] = int(r < 0 ? r + mod : r);
    }
    return out;
}

// Exact integer convolution (no modulus).
inline vector<long long> conv_ll(const vector<long long> &a, const vector<long long> &b) {
    if (a.empty() || b.empty()) return {};
    vector<u32> a1, a2, a3, b1, b2, b3;
    conv_detail::residues(a, a1, a2, a3);
    conv_detail::residues(b, b1, b2, b3);
    auto c1 = conv_raw<Garner::P1>(a1, b1);
    auto c2 = conv_raw<Garner::P2>(a2, b2);
    auto c3 = conv_raw<Garner::P3>(a3, b3);
    Garner gar;
    vector<long long> out(c1.size());
    for (size_t i = 0; i < c1.size(); i++) {
        __int128 v = Garner::centered(gar(c1[i], c2[i], c3[i]));
        assert(v >= (__int128)(-9223372036854775807LL - 1) && v <= (__int128)9223372036854775807LL &&
               "conv_ll: coefficient does not fit in long long");
        out[i] = (long long)v;
    }
    return out;
}
