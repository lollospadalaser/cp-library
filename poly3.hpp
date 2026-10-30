#pragma once
// poly3.hpp — the same polynomial operations as poly.hpp, for a modulus that is NOT NTT-friendly
// (1e9+7, a prime read from the input, ...). Every product goes through conv_arb: three NTTs plus
// CRT, so each operation costs about 3-4x the friendly-prime version.
//   vector<int> a, b;  int mod = 1000000007;
//   p_mul(a, b, mod)   p_inv(a, n, mod)   p_ln(a, n, mod)   p_exp(a, n, mod)   p_pow(a, k, n, mod)
//   (+ poly3_extra.hpp: p_divmod, p_sqrt, bostan_mori)
// Preconditions are the same as poly.hpp and are asserted: mod prime, a[0] != 0 for p_inv,
// a[0] == 1 for p_ln, a[0] == 0 for p_exp.
#include <cassert>
#include <utility>
#include <vector>
#include "conv3.hpp"
using namespace std;

inline int p_addm(int a, int b, int m) { long long s = (long long)a + b; return int(s >= m ? s - m : s); }
inline int p_subm(int a, int b, int m) { long long s = (long long)a - b; return int(s < 0 ? s + m : s); }
inline int p_mulm(int a, int b, int m) { return int((long long)a * b % m); }
inline int p_powm(int a, long long e, int m) {
    long long r = 1, b = a;
    while (e > 0) { if (e & 1) r = r * b % m; b = b * b % m, e >>= 1; }
    return int(r);
}
inline int p_invm(int a, int m) { return p_powm(a, m - 2, m); }          // m prime

// Same sparse shortcut as poly_mul: walking the non-zero pairs beats three NTTs plus CRT when one
// factor is sparse — (1 + x^100000) is 100001 coefficients with two non-zero (140 -> 18 ms).
inline vector<int> p_mul(const vector<int> &a, const vector<int> &b, int m) {
    if (a.empty() || b.empty()) return {};
    auto nz = [&](const vector<int> &v) {
        vector<pair<int, int>> r;                       // (position, value mod m), zeros dropped
        for (int i = 0; i < (int)v.size(); i++) {
            int x = v[i] % m;
            if (x < 0) x += m;
            if (x) r.push_back({i, x});
        }
        return r;
    };
    vector<pair<int, int>> ia = nz(a), ib = nz(b);
    if (ia.empty() || ib.empty()) return vector<int>(a.size() + b.size() - 1, 0);
    if ((long long)ia.size() * ib.size() <= 8 * (long long)(a.size() + b.size())) {
        vector<int> c(a.size() + b.size() - 1, 0);
        for (auto &x : ia)
            for (auto &y : ib) c[x.first + y.first] = p_addm(c[x.first + y.first], p_mulm(x.second, y.second, m), m);
        return c;
    }
    return conv_arb(a, b, m);
}

inline vector<int> p_trim(vector<int> a, int m) {
    while (!a.empty() && a.back() % m == 0) a.pop_back();
    return a;
}
inline int p_eval(const vector<int> &a, int x, int m) {                  // Horner
    long long r = 0;
    for (size_t i = a.size(); i-- > 0;) r = (r * x + a[i]) % m;
    return int(r);
}
inline vector<int> p_add(const vector<int> &a, const vector<int> &b, int m) {
    vector<int> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++) r[i] = p_addm(i < a.size() ? a[i] % m : 0, i < b.size() ? b[i] % m : 0, m);
    return r;
}
inline vector<int> p_sub(const vector<int> &a, const vector<int> &b, int m) {
    vector<int> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++) r[i] = p_subm(i < a.size() ? a[i] % m : 0, i < b.size() ? b[i] % m : 0, m);
    return r;
}
inline vector<int> p_deriv(const vector<int> &a, int m) {                // (i a_i) x^(i-1)
    if (a.size() <= 1) return {};
    vector<int> r(a.size() - 1);
    for (size_t i = 1; i < a.size(); i++) r[i - 1] = p_mulm(a[i], int(i % m), m);
    return r;
}
// a_i x^(i+1)/(i+1); every i+1 must be invertible, so the length stays below m (asserted: under
// -DNDEBUG the coefficient would silently be 0). p_ln/p_exp/p_pow inherit the limit.
inline vector<int> p_integ(const vector<int> &a, int m) {
    assert(a.size() < (size_t)m && "p_integ: keep the length below the modulus");
    vector<int> r(a.size() + 1);
    for (size_t i = 0; i < a.size(); i++) r[i + 1] = p_mulm(a[i], p_invm(int((i + 1) % m), m), m);
    return r;
}

// Newton: t <- t (2 - a t), doubling the correct prefix each round.
inline vector<int> p_inv(const vector<int> &a, int n, int m) {
    assert(!a.empty() && a[0] % m != 0 && "p_inv: constant term must be invertible");
    vector<int> t{p_invm(a[0] % m, m)};
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        vector<int> u = conv_arb(f, t, m);
        u.resize(k);
        for (int &x : u) x = x ? m - x : 0;
        u[0] = p_addm(u[0], 2 % m, m);
        t = conv_arb(t, u, m);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

inline vector<int> p_ln(const vector<int> &a, int n, int m) {            // needs a[0] == 1
    assert(!a.empty() && a[0] % m == 1 && "p_ln: constant term must be 1");
    vector<int> d = p_deriv(a, m);
    d.resize(n);
    vector<int> q = conv_arb(d, p_inv(a, n, m), m);
    q.resize(n > 0 ? n - 1 : 0);
    vector<int> r = p_integ(q, m);
    r.resize(n);
    return r;
}

inline vector<int> p_exp(const vector<int> &a, int n, int m) {           // needs a[0] == 0
    assert((a.empty() || a[0] % m == 0) && "p_exp: constant term must be 0");
    if (n <= 0) return {};
    vector<int> t{1 % m};
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> l = p_ln(t, k, m), d(k);
        for (int i = 0; i < k; i++)
            d[i] = p_subm(i < int(a.size()) ? a[i] % m : 0, i < int(l.size()) ? l[i] : 0, m);
        d[0] = p_addm(d[0], 1 % m, m);
        t = conv_arb(t, d, m);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

namespace p_detail {
// Grow the accumulator with the degree instead of padding it to n up front: degree-5 base, k = 20000,
// n = 120000 -> 151.7 ms padded against ~13 ms grown. Same fix as poly.hpp.
inline vector<int> pow_binary(const vector<int> &b0, unsigned long long k, int n, int m) {
    vector<int> r(1, 1 % m), b(b0.begin(), b0.begin() + min<size_t>(b0.size(), n));
    while (k > 0) {
        if (k & 1) { r = conv_arb(r, b, m); if ((int)r.size() > n) r.resize(n); }
        k >>= 1;
        if (k) { b = conv_arb(b, b, m); if ((int)b.size() > n) b.resize(n); }
    }
    r.resize(n);
    return r;
}
inline int bitlen(unsigned long long x) { int b = 0; while (x) { b++; x >>= 1; } return b; }
inline int popc(unsigned long long x) { int c = 0; while (x) { c += int(x & 1); x >>= 1; } return c; }
}  // namespace p_detail

// a^k mod x^n. Binary costs bits(k)+popcount(k) convolutions, but only for a dense base: a short base
// grows geometrically and wins at any k. exp/ln costs ~bits(n) whatever k is and needs a[0] == 1.
// Negative k means (1/a)^|k| and needs a[0] != 0.
inline vector<int> p_pow(const vector<int> &a, long long k, int n, int m) {
    if (n <= 0) return {};
    vector<int> b(a.begin(), a.begin() + min<size_t>(a.size(), n));
    for (int &x : b) x = int(x % m);
    if (k < 0) {
        assert(!b.empty() && b[0] != 0 && "p_pow: a^-k needs a[0] != 0");
        return p_detail::pow_binary(p_inv(b, n, m), 0ULL - (unsigned long long)k, n, m);
    }
    if (k == 0) {
        vector<int> r(n, 0);
        r[0] = 1 % m;
        return r;
    }
    int deg = 0;
    for (int i = (int)b.size() - 1; i >= 0; i--) if (b[i] % m) { deg = i; break; }
    unsigned long long uk = (unsigned long long)k;
    if (!b.empty() && b[0] == 1 % m && deg * 2 >= n &&
        p_detail::bitlen(uk) + p_detail::popc(uk) > p_detail::bitlen((unsigned long long)n)) {
        vector<int> l = p_ln(b, n, m);
        for (int &x : l) x = p_mulm(x, int(k % m), m);
        return p_exp(l, n, m);
    }
    return p_detail::pow_binary(b, uk, n, m);
}
