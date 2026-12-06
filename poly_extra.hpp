#pragma once
// poly_extra.hpp — the operations a contest template rarely needs. Everything here builds on poly.hpp.
#include "poly.hpp"

template<int P> pair<poly<P>, poly<P>> poly_divmod(const vector<mint<P>> &a0, const vector<mint<P>> &b0){
	poly<P> a = poly<P>(a0).trim(), b = poly<P>(b0).trim();
	int n = a.n(), m = b.n();
	if(!m || n < m)
		return {{}, a};
	int d = n - m + 1;
	poly<P> rb(b.rbegin(), b.rend());
	rb.resize(d);
	poly<P> q = poly<P>(a.rbegin(), a.rend()) * rb.inv(d);
	q.resize(d);
	reverse(q.begin(), q.end());
	return {q, (a - b * q).modxk(m - 1)};
}

template<int P> poly<P> poly_sqrt(const vector<mint<P>> &a0, int n){
	poly<P> a(a0), t{mint<P>(1)};
	mint<P> half = mint<P>(2).inv();
	for(int m = 1; m < n; m <<= 1){
		int k = min(2 * m, n);
		t = (t + a.modxk(k) * t.inv(k)).modxk(k) * half;
	}
	return t.modxk(n);
}

template<int P> mint<P> bostan_mori(vector<mint<P>> p, vector<mint<P>> q, long long k){
	while(k > 0){
		poly<P> qm = q;
		for(size_t i = 1; i < qm.size(); i += 2)
			qm[i] = -qm[i];
		poly<P> s = p * qm, t = q * qm, np, nq;
		for(size_t i = size_t(k & 1); i < s.size(); i += 2)
			np.pb(s[i]);
		for(size_t i = 0; i < t.size(); i += 2)
			nq.pb(t[i]);
		p = np, q = nq, k >>= 1;
	}
	return p.empty() ? mint<P>(0) : p[0] / q[0];
}
