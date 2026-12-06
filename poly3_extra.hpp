#pragma once
// poly3_extra.hpp — the rarely needed operations, for a modulus that is not NTT-friendly.
// Everything here builds on poly3.hpp:  p_divmod(a, b, m)  p_sqrt(a, n, m)  bostan_mori(p, q, k, m)
#include "poly3.hpp"

inline pair<vector<int>, vector<int>> p_divmod(const vector<int> &a0, const vector<int> &b0, int m){
	poly3 a = poly3(a0, m).trim(), b = poly3(b0, m).trim();
	int d0 = b.n();
	if(!d0 || a.n() < d0)
		return {{}, a};
	int d = a.n() - d0 + 1;
	poly3 rb(vector<int>(b.rbegin(), b.rend()), m);
	rb.resize(d);
	poly3 q = poly3(vector<int>(a.rbegin(), a.rend()), m) * rb.inv(d);
	q.resize(d);
	reverse(q.begin(), q.end());
	poly3 r = a - b * q;
	r.resize(d0 - 1);
	return {q, r};
}

inline vector<int> p_sqrt(const vector<int> &a0, int n, int m){
	if(n <= 0)
		return {};
	poly3 a(a0, m), t(vector<int>{1}, m);
	int half = p_invm(2 % m, m);
	for(int s = 1; s < n; s <<= 1){
		int k = min(2 * s, n);
		t = (t + a.modxk(k) * t.inv(k)).modxk(k) * half;
	}
	return t.modxk(n);
}

inline int bostan_mori(const vector<int> &p0, const vector<int> &q0, long long k, int m){
	poly3 p(p0, m), q(q0, m);
	while(k > 0){
		poly3 qm = q;
		rep(i, qm.n())
			if(i & 1)
				qm[i] = qm[i] ? m - qm[i] : 0;
		poly3 s = p * qm, t = q * qm, np(m), nq(m);
		for(size_t i = size_t(k & 1); i < s.size(); i += 2)
			np.pb(s[i]);
		for(size_t i = 0; i < t.size(); i += 2)
			nq.pb(t[i]);
		p = np, q = nq, k >>= 1;
	}
	return p.empty() ? 0 : p_mulm(p[0], p_invm(q[0] % m, m), m);
}
