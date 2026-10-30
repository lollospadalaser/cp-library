#pragma once
// poly_extra.hpp — the operations a contest template rarely needs. Everything here builds on poly.hpp.
#include "poly.hpp"

// a = b q + r with deg r < deg b: invert the reversed divisor, so one division is one inversion.
template <int P> pair<poly<P>, poly<P>> poly_divmod(const poly<P> &a0, const poly<P> &b0) {
    poly<P> a = poly_trim(a0), b = poly_trim(b0);
    assert(!b.empty() && "poly_divmod: divisor must be non-zero");
    int n = (int)a.size(), m = (int)b.size();
    if (n < m) return {{}, a};
    int d = n - m + 1;
    poly<P> rb(b.rbegin(), b.rend());
    rb.resize(d);
    poly<P> q = conv(poly<P>(a.rbegin(), a.rend()), poly_inv(rb, d));
    q.resize(d);
    reverse(q.begin(), q.end());
    poly<P> r = poly_sub(a, conv(b, q));
    r.resize(m - 1);
    return {q, r};
}

// sqrt by Newton: t <- (t + a/t)/2. Needs a[0] == 1 (for a[0] = c^2, scale by c first).
template <int P> poly<P> poly_sqrt(const poly<P> &a, int n) {
    assert(!a.empty() && a[0] == mint<P>(1) && "poly_sqrt: constant term must be 1");
    if (n <= 0) return {};
    poly<P> t{mint<P>(1)};
    mint<P> half = mint<P>(2).inv();
    for (int m = 1; m < n; m <<= 1) {
        int k = min(2 * m, n);
        poly<P> u = conv(poly<P>(a.begin(), a.begin() + min<int>((int)a.size(), k)), poly_inv(t, k));
        u.resize(k);
        t.resize(k);
        for (int i = 0; i < k; i++) t[i] = (t[i] + u[i]) * half;
    }
    t.resize(n);
    return t;
}

// [x^k] p/q in O(n log n log k): halve k, replacing q(x) by q(-x). Needs q[0] != 0.
template <int P> mint<P> bostan_mori(poly<P> p, poly<P> q, long long k) {
    assert(!q.empty() && q[0] != mint<P>(0) && "bostan_mori: q[0] must be non-zero");
    while (k > 0) {
        poly<P> qm = q;
        for (size_t i = 1; i < qm.size(); i += 2) qm[i] = -qm[i];
        poly<P> s = conv(p, qm), t = conv(q, qm), np, nq;
        for (size_t i = size_t(k & 1); i < s.size(); i += 2) np.push_back(s[i]);
        for (size_t i = 0; i < t.size(); i += 2) nq.push_back(t[i]);
        p = np, q = nq, k >>= 1;
    }
    return p.empty() ? mint<P>(0) : p[0] / q[0];
}
