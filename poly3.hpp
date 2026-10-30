#pragma once
// poly3.hpp — the same polynomial operations as poly.hpp, for a modulus that is NOT NTT-friendly
// (1e9+7, a prime read from the input, ...). Every multiplication goes through conv_arb, which runs
// three NTTs plus CRT, so each operation costs about 3-4x the friendly-prime version.
//   vector<int> a, b;   int mod = 1000000007;
//   p_mul(a, b, mod)      p_inv(a, n, mod)      p_ln(a, n, mod)     p_exp(a, n, mod)
//   p_pow(a, k, n, mod)   p_sqrt(a, n, mod)     p_divmod(a, b, mod)  bostan_mori(p, q, k, mod)
// Same preconditions as poly.hpp: mod must be PRIME, inverses must exist (a[0] != 0 for p_inv,
// a[0] == 1 for p_ln and p_sqrt, a[0] == 0 for p_exp).
#include <algorithm>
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
inline int p_invm(int a, int m) { return p_powm(a, m - 2, m); }        // m prime

inline vector<int> p_mul(const vector<int> &a, const vector<int> &b, int m) { return conv_arb(a, b, m); }

// drop trailing zeros (the canonical form; divmod needs it), and evaluate at one point by Horner
inline vector<int> p_trim(vector<int> a, int m) {
    while (!a.empty() && a.back() % m == 0) a.pop_back();
    return a;
}
inline int p_eval(const vector<int> &a, int x, int m) {
    long long r = 0;
    for (size_t i = a.size(); i-- > 0;) r = (r * x + a[i]) % m;
    return int(r);
}

inline vector<int> p_add(const vector<int> &a, const vector<int> &b, int m) {
    vector<int> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++)
        r[i] = p_addm(i < a.size() ? a[i] : 0, i < b.size() ? b[i] : 0, m);
    return r;
}

inline vector<int> p_sub(const vector<int> &a, const vector<int> &b, int m) {
    vector<int> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++)
        r[i] = p_subm(i < a.size() ? a[i] : 0, i < b.size() ? b[i] : 0, m);
    return r;
}

inline vector<int> p_deriv(const vector<int> &a, int m) {
    if (a.size() <= 1) return {};
    vector<int> r(a.size() - 1);
    for (size_t i = 1; i < a.size(); i++) r[i - 1] = p_mulm(a[i], int(i % m), m);
    return r;
}

inline vector<int> p_integ(const vector<int> &a, int m) {
    vector<int> r(a.size() + 1);
    for (size_t i = 0; i < a.size(); i++) r[i + 1] = p_mulm(a[i], p_invm(int((i + 1) % m), m), m);
    return r;
}

// a^-1 mod x^n, Newton: t <- t (2 - a t)
inline vector<int> p_inv(const vector<int> &a, int n, int m) {
    assert(!a.empty() && a[0] % m != 0 && "p_inv: constant term must be invertible");
    vector<int> t{p_invm(a[0] % m, m)};
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        vector<int> u = conv_arb(f, t, m);                              // a t mod x^k
        u.resize(k);
        for (int &x : u) x = x ? m - x : 0;
        u[0] = p_addm(u[0], 2 % m, m);
        t = conv_arb(t, u, m);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

inline pair<vector<int>, vector<int>> p_divmod(const vector<int> &a0, const vector<int> &b0, int m) {
    vector<int> a = p_trim(a0, m), b = p_trim(b0, m);
    assert(!b.empty() && "p_divmod: divisor must be non-zero");
    int n = int(a.size()), d0 = int(b.size());
    if (n < d0) return {{}, a};
    int d = n - d0 + 1;
    vector<int> ra(a.rbegin(), a.rend()), rb(b.rbegin(), b.rend());
    rb.resize(d);
    vector<int> q = conv_arb(ra, p_inv(rb, d, m), m);
    q.resize(d);
    reverse(q.begin(), q.end());
    vector<int> r = p_sub(a, conv_arb(b, q, m), m);
    r.resize(d0 - 1);
    return {q, r};
}

inline vector<int> p_ln(const vector<int> &a, int n, int m) {
    assert(!a.empty() && a[0] % m == 1 && "p_ln: constant term must be 1");
    vector<int> d = p_deriv(a, m);
    d.resize(n);
    vector<int> q = conv_arb(d, p_inv(a, n, m), m);                     // a'/a
    q.resize(n > 0 ? n - 1 : 0);
    vector<int> r = p_integ(q, m);
    r.resize(n);
    return r;
}

inline vector<int> p_exp(const vector<int> &a, int n, int m) {
    assert((a.empty() || a[0] % m == 0) && "p_exp: constant term must be 0");
    if (n <= 0) return {};
    vector<int> t{1 % m};
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> l = p_ln(t, k, m);
        vector<int> d(k);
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
// The accumulator starts at length 1 and grows with the degree — padding it to n up front makes every
// convolution run at the full truncation length (measured 13x on a degree-5 base, k = 20000,
// n = 120000). Same fix as poly.hpp.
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

inline vector<int> p_pow(const vector<int> &a, long long k, int n, int m) {
    if (n <= 0) return {};
    vector<int> b(a.begin(), a.begin() + min<size_t>(a.size(), n));
    for (int &x : b) x = int(x % m);
    if (k < 0) {                                                        // a^-k = (1/a)^|k|
        assert(!b.empty() && b[0] != 0 && "p_pow: a^-k needs a[0] != 0");
        return p_detail::pow_binary(p_inv(b, n, m), 0ULL - (unsigned long long)k, n, m);
    }
    if (k == 0) {                                                       // a^0 = 1, padded to n terms
        vector<int> r(n, 0);
        r[0] = 1 % m;
        return r;
    }
    // same cost comparison as poly.hpp: exp/ln only for a dense base with bits(k)+popcount(k) > bits(n)
    int deg = 0;
    for (int i = (int)b.size() - 1; i >= 0; i--) if (b[i] % m) { deg = i; break; }
    bool dense = deg * 2 >= n;
    unsigned long long uk = (unsigned long long)k;
    if (!b.empty() && b[0] == 1 % m && dense &&
        p_detail::bitlen(uk) + p_detail::popc(uk) > p_detail::bitlen((unsigned long long)n)) {
        vector<int> l = p_ln(b, n, m);
        for (int &x : l) x = p_mulm(x, int(k % m), m);
        return p_exp(l, n, m);
    }
    return p_detail::pow_binary(b, uk, n, m);
}

inline vector<int> p_sqrt(const vector<int> &a, int n, int m) {
    assert(!a.empty() && a[0] % m == 1 && "p_sqrt: constant term must be 1");
    if (n <= 0) return {};
    vector<int> t{1 % m};
    int half = p_invm(2 % m, m);
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        vector<int> u = conv_arb(f, p_inv(t, k, m), m);                 // a / t
        u.resize(k);
        t.resize(k);
        for (int i = 0; i < k; i++) t[i] = p_mulm(p_addm(t[i], u[i], m), half, m);
    }
    t.resize(n);
    return t;
}

inline int bostan_mori(vector<int> p, vector<int> q, long long k, int m) {
    assert(!q.empty() && q[0] % m != 0 && "bostan_mori: q[0] must be non-zero");
    while (k > 0) {
        vector<int> qm = q;
        for (size_t i = 1; i < qm.size(); i += 2) qm[i] = qm[i] ? m - qm[i] : 0;   // q(-x)
        vector<int> s = conv_arb(p, qm, m), t = conv_arb(q, qm, m);
        vector<int> np, nq;
        for (size_t i = size_t(k & 1); i < s.size(); i += 2) np.push_back(s[i]);
        for (size_t i = 0; i < t.size(); i += 2) nq.push_back(t[i]);
        p = np, q = nq;
        k >>= 1;
    }
    return p.empty() ? 0 : p_mulm(p[0], p_invm(q[0] % m, m), m);
}
