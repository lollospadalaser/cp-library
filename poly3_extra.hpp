#pragma once
// poly3_extra.hpp — the polynomial operations a contest template rarely needs, for a modulus that is
// not NTT-friendly. Everything here builds on poly3.hpp.
//   p_divmod(a, b, m)   p_sqrt(a, n, m)   bostan_mori(p, q, k, m)
#include "poly3.hpp"

// a = b q + r with deg r < deg b: invert the reversed divisor, so one division is one inversion.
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

// sqrt by Newton: t <- (t + a/t)/2. Needs a[0] == 1.
inline vector<int> p_sqrt(const vector<int> &a, int n, int m) {
    assert(!a.empty() && a[0] % m == 1 && "p_sqrt: constant term must be 1");
    if (n <= 0) return {};
    vector<int> t{1 % m};
    int half = p_invm(2 % m, m);
    for (int s = 1; s < n; s <<= 1) {
        int k = min(2 * s, n);
        vector<int> f(a.begin(), a.begin() + min<int>(int(a.size()), k));
        vector<int> u = conv_arb(f, p_inv(t, k, m), m);
        u.resize(k);
        t.resize(k);
        for (int i = 0; i < k; i++) t[i] = p_mulm(p_addm(t[i], u[i], m), half, m);
    }
    t.resize(n);
    return t;
}

// [x^k] p/q in O(n log n log k): halve k, replacing q(x) by q(-x). Needs q[0] != 0.
inline int bostan_mori(vector<int> p, vector<int> q, long long k, int m) {
    assert(!q.empty() && q[0] % m != 0 && "bostan_mori: q[0] must be non-zero");
    while (k > 0) {
        vector<int> qm = q;
        for (size_t i = 1; i < qm.size(); i += 2) qm[i] = qm[i] ? m - qm[i] : 0;
        vector<int> s = conv_arb(p, qm, m), t = conv_arb(q, qm, m), np, nq;
        for (size_t i = size_t(k & 1); i < s.size(); i += 2) np.push_back(s[i]);
        for (size_t i = 0; i < t.size(); i += 2) nq.push_back(t[i]);
        p = np, q = nq, k >>= 1;
    }
    return p.empty() ? 0 : p_mulm(p[0], p_invm(q[0] % m, m), m);
}
