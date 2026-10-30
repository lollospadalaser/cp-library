#pragma once
// poly.hpp — polynomials on vector<mint<P>>, P a prime. Short on purpose.
//   poly_mul poly_inv poly_ln poly_exp poly_pow  (+ poly_extra.hpp: divmod sqrt bostan_mori)
//   poly_trim poly_eval poly_add poly_sub poly_deriv poly_integ
// Two measured choices: poly_mul walks the non-zero pairs when there are few, and poly_pow picks
// binary vs exp/ln by cost instead of a fixed rule. Include conv_fast.hpp first for the radix-4 core.
#include <cassert>
#include <utility>
#include <vector>
#ifndef CONV_CORE_LOADED
#include "conv.hpp"
#endif
using namespace std;

template <int P> using poly = vector<mint<P>>;

template <int P> poly<P> poly_trim(poly<P> a) { while (!a.empty() && a.back() == mint<P>(0)) a.pop_back(); return a; }

// Walking the non-zero pairs beats three transforms when one factor is sparse, e.g. (1 + x^100000):
// 100001 coefficients, two non-zero, 140 -> 18 ms. Nothing is allocated on the transform path.
template <int P> poly<P> poly_mul(const poly<P> &a, const poly<P> &b) {
    if (a.empty() || b.empty()) return {};
    long long na = 0, nb = 0;
    for (const mint<P> &x : a) na += x != mint<P>(0);
    for (const mint<P> &x : b) nb += x != mint<P>(0);
    if (!na || !nb) return poly<P>(a.size() + b.size() - 1);
    if (na * nb <= 8 * (long long)(a.size() + b.size())) {
        vector<int> ia, ib;
        for (int i = 0; i < (int)a.size(); i++) if (a[i] != mint<P>(0)) ia.push_back(i);
        for (int i = 0; i < (int)b.size(); i++) if (b[i] != mint<P>(0)) ib.push_back(i);
        poly<P> c(a.size() + b.size() - 1);
        for (int i : ia) for (int j : ib) c[i + j] += a[i] * b[j];
        return c;
    }
    return conv(a, b);
}

template <int P> poly<P> poly_add(const poly<P> &a, const poly<P> &b) {
    poly<P> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++) r[i] = (i < a.size() ? a[i] : mint<P>(0)) + (i < b.size() ? b[i] : mint<P>(0));
    return r;
}
template <int P> poly<P> poly_sub(const poly<P> &a, const poly<P> &b) {
    poly<P> r(max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); i++) r[i] = (i < a.size() ? a[i] : mint<P>(0)) - (i < b.size() ? b[i] : mint<P>(0));
    return r;
}
template <int P> mint<P> poly_eval(const poly<P> &a, mint<P> x) {                      // Horner
    mint<P> r(0);
    for (int i = (int)a.size(); i--;) r = r * x + a[i];
    return r;
}
template <int P> poly<P> poly_deriv(const poly<P> &a) {                                // (i a_i) x^(i-1)
    poly<P> r(a.size() ? a.size() - 1 : 0);
    for (size_t i = 1; i < a.size(); i++) r[i - 1] = a[i] * mint<P>((long long)i);
    return r;
}
// a_i x^(i+1)/(i+1); every i+1 must be invertible, so the length stays below P (asserted: under
// -DNDEBUG the coefficient would silently be 0). poly_ln/exp/pow inherit the limit.
template <int P> poly<P> poly_integ(const poly<P> &a) {
    assert(a.size() < (size_t)P && "poly_integ: keep the length below P");
    poly<P> r(a.size() + 1);
    for (size_t i = 0; i < a.size(); i++) r[i + 1] = a[i] * mint<P>((long long)i + 1).inv();
    return r;
}

// Newton: t <- t (2 - a t), doubling the correct prefix each round.
template <int P> poly<P> poly_inv(const poly<P> &a, int n) {
    assert(!a.empty() && a[0] != mint<P>(0) && "poly_inv: a[0] must be invertible");
    poly<P> t{a[0].inv()};
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> u = conv(poly<P>(a.begin(), a.begin() + min<int>((int)a.size(), k)), t);
        u.resize(k);
        for (mint<P> &x : u) x = -x;
        u[0] += mint<P>(2);
        t = conv(t, u);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

template <int P> poly<P> poly_ln(const poly<P> &a, int n) {                            // needs a[0] == 1
    assert(!a.empty() && a[0] == mint<P>(1) && "poly_ln: constant term must be 1");
    poly<P> d = poly_deriv(a);
    d.resize(n);
    poly<P> q = conv(d, poly_inv(a, n));
    q.resize(n > 0 ? n - 1 : 0);
    poly<P> r = poly_integ(q);
    r.resize(n);
    return r;
}

template <int P> poly<P> poly_exp(const poly<P> &a, int n) {                           // needs a[0] == 0
    assert((a.empty() || a[0] == mint<P>(0)) && "poly_exp: constant term must be 0");
    if (n <= 0) return {};
    poly<P> t{mint<P>(1)};
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> l = poly_ln(t, k), d(k);
        for (int i = 0; i < k; i++) d[i] = (i < (int)a.size() ? a[i] : mint<P>(0)) - (i < (int)l.size() ? l[i] : mint<P>(0));
        d[0] += mint<P>(1);
        t = conv(t, d);
        t.resize(k);
    }
    t.resize(n);
    return t;
}

namespace poly_detail {
// Grow the accumulator with the degree instead of padding it to n up front: degree-5 base, k = 20000,
// n = 120000 -> 151.7 ms padded against ~13 ms grown.
template <int P> poly<P> pow_binary(const poly<P> &b0, unsigned long long k, int n) {
    poly<P> r(1);
    r[0] = mint<P>(1);
    poly<P> b(b0.begin(), b0.begin() + min<size_t>(b0.size(), n));
    while (k) {
        if (k & 1) { r = conv(r, b); if ((int)r.size() > n) r.resize(n); }
        k >>= 1;
        if (k) { b = conv(b, b); if ((int)b.size() > n) b.resize(n); }
    }
    r.resize(n);
    return r;
}
inline int bitlen(unsigned long long x) { int b = 0; while (x) { b++; x >>= 1; } return b; }
inline int popc(unsigned long long x) { int c = 0; while (x) { c += int(x & 1); x >>= 1; } return c; }
}  // namespace poly_detail

// a^k mod x^n. Binary costs bits(k)+popcount(k) convolutions, but only for a dense base: a short base
// grows geometrically and wins at any k. exp/ln costs ~bits(n) whatever k is and needs a[0] == 1.
// Negative k means (1/a)^|k| and needs a[0] != 0.
template <int P> poly<P> poly_pow(const poly<P> &a, long long k, int n) {
    if (n <= 0) return {};
    poly<P> b(a.begin(), a.begin() + min<size_t>(a.size(), n));
    if (k < 0) {
        assert(!b.empty() && b[0] != mint<P>(0) && "poly_pow: a^-k needs a[0] != 0");
        return poly_detail::pow_binary(poly_inv(b, n), 0ULL - (unsigned long long)k, n);
    }
    if (k == 0) { poly<P> r(n); r[0] = mint<P>(1); return r; }
    unsigned long long uk = (unsigned long long)k;
    bool dense = 2 * (int(poly_trim(b).size()) - 1) >= n;
    if (!b.empty() && b[0] == mint<P>(1) && dense &&
        poly_detail::bitlen(uk) + poly_detail::popc(uk) > poly_detail::bitlen((unsigned long long)n)) {
        poly<P> l = poly_ln(b, n);
        for (mint<P> &x : l) x *= mint<P>(k);
        return poly_exp(l, n);
    }
    return poly_detail::pow_binary(b, uk, n);
}
