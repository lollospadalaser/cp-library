#pragma once
// poly.hpp — contest edition. Polynomial operations on vector<mint<P>>, P a friendly prime.
// Multiplication is convolution; everything else here is Newton iteration on top of it.
//   poly<P> a, b;                              // a coefficient i is the coefficient of x^i
//   poly_mul(a, b)                             // = conv(a, b)
//   poly_inv(a, n)                             // a^-1 mod x^n          needs a[0] != 0
//   auto [q, r] = poly_divmod(a, b);           // a = b q + r, deg r < deg b
//   poly_ln(a, n)                              // ln a mod x^n          needs a[0] == 1
//   poly_exp(a, n)                             // exp a mod x^n         needs a[0] == 0
//   poly_pow(a, k, n)                          // a^k mod x^n
//   poly_sqrt(a, n)                            // sqrt a mod x^n        needs a[0] == 1
//   bostan_mori(p, q, k)                       // [x^k] p(x)/q(x), k up to 1e18
// Uses whichever conv core is loaded (conv.hpp or conv_fast.hpp). The default is the short radix-2
// core; putting `#include "conv_fast.hpp"` before this file swaps in the radix-4 one — measured 1.41x
// on a single 2^18 multiply (19.0 -> 13.5 ms) and 1.8x on a convolution-heavy problem, at the cost of
// the longer core. poly3.hpp is the same API for a modulus that is not NTT-friendly. Everything here
// needs P prime (there must be inverses).
#include <cassert>
#include <utility>
#include <vector>
#ifndef CONV_CORE_LOADED
#include "conv.hpp"
#endif
using namespace std;

template <int P> using poly = vector<mint<P>>;

// Multiplication, picking the cheaper of two routes. Three transforms cost about 25*L multiply-adds
// for a result of length L; walking the non-zeros of the sparser operand against the whole of the
// other costs nnz_min*len_other. When that second number is smaller the term-by-term product wins by
// an order of magnitude, which happens constantly with factors like (1 + x^100000) — 100001
// coefficients, two of them non-zero. Measured on a problem with 1909 distinct weights: always-NTT
// 140 ms, with this check 14 ms.
template <int P> poly<P> poly_mul(const poly<P> &a, const poly<P> &b) {
    if (a.empty() || b.empty()) return {};
    long long na = 0, nb = 0;
    for (const mint<P> &x : a) na += (x != mint<P>(0));
    for (const mint<P> &x : b) nb += (x != mint<P>(0));
    if (na == 0 || nb == 0) return poly<P>(a.size() + b.size() - 1);
    long long cost = na * nb;                          // pairs actually touched
    if (cost <= 8 * (long long)(a.size() + b.size())) {
        vector<int> ia, ib;                            // non-zero positions, so the inner loop is short too
        for (size_t i = 0; i < a.size(); i++) if (a[i] != mint<P>(0)) ia.push_back(int(i));
        for (size_t i = 0; i < b.size(); i++) if (b[i] != mint<P>(0)) ib.push_back(int(i));
        poly<P> c(a.size() + b.size() - 1);
        for (int i : ia)
            for (int j : ib) c[i + j] += a[i] * b[j];
        return c;
    }
    return conv(a, b);
}

// Drop trailing zero coefficients — the canonical form, and what divmod assumes. [1,1,0,0] and [1,1]
// are the same polynomial; without this, divmod's "leading coefficient must be non-zero" check
// rejects perfectly valid input.
template <int P> poly<P> poly_trim(poly<P> a) {
    while (!a.empty() && a.back() == mint<P>(0)) a.pop_back();
    return a;
}

// a(x) at a single point, by Horner. O(n).
template <int P> mint<P> poly_eval(const poly<P> &a, mint<P> x) {
    mint<P> r(0);
    for (size_t i = a.size(); i-- > 0;) r = r * x + a[i];
    return r;
}

template <int P> poly<P> poly_add(const poly<P> &a, const poly<P> &b) {
    poly<P> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++)
        r[i] = (i < a.size() ? a[i] : mint<P>(0)) + (i < b.size() ? b[i] : mint<P>(0));
    return r;
}

template <int P> poly<P> poly_sub(const poly<P> &a, const poly<P> &b) {
    poly<P> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++)
        r[i] = (i < a.size() ? a[i] : mint<P>(0)) - (i < b.size() ? b[i] : mint<P>(0));
    return r;
}

template <int P> poly<P> poly_deriv(const poly<P> &a) {                 // (a_i i) x^(i-1)
    if (a.size() <= 1) return {};
    poly<P> r(a.size() - 1);
    for (size_t i = 1; i < a.size(); i++) r[i - 1] = a[i] * mint<P>((long long)i);
    return r;
}

// a_i x^(i+1) / (i+1). Dividing by i+1 needs i+1 invertible mod P, so the degree must stay below
// P-1; past that the coefficient is undefined (silently 0 under -DNDEBUG, which is why this is an
// assert and not a comment). poly_ln, poly_exp and poly_pow inherit the same limit.
template <int P> poly<P> poly_integ(const poly<P> &a) {
    assert(a.size() < (size_t)P && "poly_integ: need every i+1 < P, so keep the length below P");
    poly<P> r(a.size() + 1);
    for (size_t i = 0; i < a.size(); i++) r[i + 1] = a[i] * mint<P>((long long)i + 1).inv();
    return r;
}

// a^-1 mod x^n by Newton: t <- t (2 - a t), doubling the number of correct terms each round.
template <int P> poly<P> poly_inv(const poly<P> &a, int n) {
    assert(!a.empty() && a[0] != mint<P>(0) && "poly_inv: constant term must be invertible");
    poly<P> t{a[0].inv()};
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        poly<P> u = conv(f, t);                                        // a t mod x^k
        u.resize(k);
        for (mint<P> &x : u) x = -x;
        u[0] += mint<P>(2);
        t = conv(t, u);                                                // t (2 - a t)
        t.resize(k);
    }
    t.resize(n);
    return t;
}

// a = b q + r with deg r < deg b, by inverting the reversed b (one division is one inversion).
// Trailing zeros are trimmed first, so [1,1,0,0] is accepted as 1 + x.
template <int P> pair<poly<P>, poly<P>> poly_divmod(const poly<P> &a0, const poly<P> &b0) {
    poly<P> a = poly_trim(a0), b = poly_trim(b0);
    assert(!b.empty() && "poly_divmod: divisor must be non-zero");
    int n = int(a.size()), m = int(b.size());
    if (n < m) return {{}, a};
    int d = n - m + 1;
    poly<P> ra(a.rbegin(), a.rend()), rb(b.rbegin(), b.rend());
    rb.resize(d);                                                       // rev(b) mod x^d
    poly<P> q = conv(ra, poly_inv(rb, d));
    q.resize(d);
    reverse(q.begin(), q.end());
    poly<P> r = poly_sub(a, conv(b, q));
    r.resize(m - 1);
    return {q, r};
}

// ln a = integral(a' / a). Needs a[0] == 1.
template <int P> poly<P> poly_ln(const poly<P> &a, int n) {
    assert(!a.empty() && a[0] == mint<P>(1) && "poly_ln: constant term must be 1");
    poly<P> d = poly_deriv(a);
    d.resize(n);
    poly<P> q = conv(d, poly_inv(a, n));                                // a' / a
    q.resize(n > 0 ? n - 1 : 0);
    poly<P> r = poly_integ(q);
    r.resize(n);
    return r;
}

// exp a by Newton: t <- t (1 - ln t + a), again doubling each round. Needs a[0] == 0.
template <int P> poly<P> poly_exp(const poly<P> &a, int n) {
    assert((a.empty() || a[0] == mint<P>(0)) && "poly_exp: constant term must be 0");
    if (n <= 0) return {};
    poly<P> t{mint<P>(1)};
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> l = poly_ln(t, k);
        poly<P> d(k);
        for (int i = 0; i < k; i++)
            d[i] = (i < int(a.size()) ? a[i] : mint<P>(0)) - (i < int(l.size()) ? l[i] : mint<P>(0));
        d[0] += mint<P>(1);
        t = conv(t, d);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

namespace poly_detail {
// square-and-multiply on an unsigned exponent, truncated to n terms.
//
// The accumulator starts at length 1 and grows with the true degree. Padding it to n up front makes
// every convolution run at the full truncation length even while the degree is still tiny: for a
// degree-5 base raised to k = 20000 with n = 120000 that is 19 transforms at 2^18 instead of the
// last two or three, measured 151.7 ms -> 14.0 ms (10.8x). Truncating by degree is lossless.
template <int P> poly<P> pow_binary(const poly<P> &b0, unsigned long long k, int n) {
    poly<P> r(1);
    r[0] = mint<P>(1);
    poly<P> b(b0.begin(), b0.begin() + min<size_t>(b0.size(), n));
    while (k > 0) {
        if (k & 1) { r = conv(r, b); if ((int)r.size() > n) r.resize(n); }
        k >>= 1;
        if (k) { b = conv(b, b); if ((int)b.size() > n) b.resize(n); }
    }
    r.resize(n);
    return r;
}

// cost of each route, in full-size convolutions. Binary's convolutions grow geometrically with the
// degree, so with a short base the whole run is dominated by its last two or three and costs about
// the same whatever k is; it only degenerates to one full-size convolution per bit when the base is
// already dense. exp/ln costs a fixed ~bits(n) of them. Measured at n = 2^17: dense base, k = 1024
// binary 86.9 / exp 127.3; k = 20000 binary 154.1 / exp 127.4; k = 2^17-1 binary 263.7 / exp 126.2;
// degree-5 base, k = 20000, n = 120000 binary 14.0 / exp 110.
inline int bitlen(unsigned long long x) {
    int b = 0;
    while (x) { b++; x >>= 1; }
    return b;
}
inline int popcount_ll(unsigned long long x) {
    int c = 0;
    while (x) { c += int(x & 1); x >>= 1; }
    return c;
}
}  // namespace poly_detail

// a^k mod x^n. Two strategies, and which wins is measurable: binary exponentiation costs
// bits(k) + popcount(k) convolutions when the base is dense, exp(k ln a) costs about bits(n) of them
// whatever k is, and a short base makes binary cheap regardless of k. Needs a[0] == 1 for the
// exp/ln route. A negative k means (1/a)^|k| and needs a[0] != 0.
template <int P> poly<P> poly_pow(const poly<P> &a, long long k, int n) {
    if (n <= 0) return {};
    if (k < 0) {
        poly<P> b(a.begin(), a.begin() + min<size_t>(a.size(), n));
        assert(!b.empty() && b[0] != mint<P>(0) && "poly_pow: a^-k needs a[0] != 0");
        return poly_detail::pow_binary(poly_inv(b, n), 0ULL - (unsigned long long)k, n);
    }
    if (k == 0) {                                                       // a^0 = 1, padded to n terms
        poly<P> r(n);
        r[0] = mint<P>(1);
        return r;
    }
    poly<P> b(a.begin(), a.begin() + min<size_t>(a.size(), n));
    unsigned long long uk = (unsigned long long)k;
    int deg = int(poly_trim(b).size()) - 1;
    bool dense = deg * 2 >= n;
    if (!b.empty() && b[0] == mint<P>(1) && dense &&
        poly_detail::bitlen(uk) + poly_detail::popcount_ll(uk) > poly_detail::bitlen((unsigned long long)n)) {
        poly<P> l = poly_ln(b, n);
        for (mint<P> &x : l) x *= mint<P>(k);                           // k is reduced mod P, which is right
        return poly_exp(l, n);
    }
    return poly_detail::pow_binary(b, uk, n);
}

// sqrt a by Newton: t <- (t + a/t) / 2. Needs a[0] == 1 (for a[0] = c^2, scale: sqrt(a) = c sqrt(a/c^2)).
template <int P> poly<P> poly_sqrt(const poly<P> &a, int n) {
    assert(!a.empty() && a[0] == mint<P>(1) && "poly_sqrt: constant term must be 1");
    if (n <= 0) return {};
    poly<P> t{mint<P>(1)};
    mint<P> half = mint<P>(2).inv();
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        poly<P> u = conv(f, poly_inv(t, k));                            // a / t
        u.resize(k);
        t.resize(k);
        for (int i = 0; i < k; i++) t[i] = (t[i] + u[i]) * half;
    }
    t.resize(n);
    return t;
}

// [x^k] p(x)/q(x) in O(n log n log k): keep halving k, replacing q(x) by q(-x), which is the standard
// even/odd decimation. Needs q[0] != 0. This is how a linear recurrence gets its k-th term fast.
template <int P> mint<P> bostan_mori(poly<P> p, poly<P> q, long long k) {
    assert(!q.empty() && q[0] != mint<P>(0) && "bostan_mori: q[0] must be non-zero");
    while (k > 0) {
        poly<P> qm = q;
        for (size_t i = 1; i < qm.size(); i += 2) qm[i] = -qm[i];       // q(-x)
        poly<P> s = conv(p, qm), t = conv(q, qm);
        poly<P> np, nq;
        for (size_t i = size_t(k & 1); i < s.size(); i += 2) np.push_back(s[i]);
        for (size_t i = 0; i < t.size(); i += 2) nq.push_back(t[i]);
        p = np, q = nq;
        k >>= 1;
    }
    return p.empty() ? mint<P>(0) : p[0] / q[0];
}
