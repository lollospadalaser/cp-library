#pragma once
// NTT convolution modulo a friendly prime: 998244353, 167772161, 469762049, 754974721, 1004535809.
#include "mint.hpp"
#include "macros.hpp"
using namespace std;

#define CONV_CORE_LOADED 1

inline ui pw(ui a, ull e, ui m){
	ull r = 1, b = a;
	while(e){
		if(e & 1) r = r * b % m;
		b = b * b % m, e >>= 1;
	}
	return ui(r);
}

template <ui MOD>
static void ntt(vector<ui> &a){
	int n = a.size();
	static vector<ui> rt;
	if(rt.size() != n){
		rt.assign(n, 1);
		ui g = 2;
		while(pw(g, (MOD - 1) / 2, MOD) == 1)
			g++;
		ui w = pw(g, (MOD - 1) / n, MOD);
		reps(i, 1, n) rt[i] = ui(ull(rt[i - 1]) * w % MOD);
	}
	for(int i = 1, j = 0; i < n; i++){
		int b = n >> 1;
		for(; j & b; b >>= 1)
			j ^= b;
		j ^= b;
		if(i < j) swap(a[i], a[j]);
	}
	for(int k = 1; k < n; k <<= 1)
		for(int i = 0; i < n; i += k << 1)
			rep(j, k){
				ui u = a[i + j], v = ui(ull(a[i + j + k]) * rt[j * (n / (k << 1))] % MOD);
				ui s = u + v;
				a[i + j] = s >= MOD ? s - MOD : s;
				a[i + j + k] = u >= v ? u - v : u + MOD - v;
			}
}

template <ui MOD>
vector<ui> conv_raw(vector<ui> a, vector<ui> b){
	int n = a.size(), m = b.size();
	if(!n || !m) return {};
	int z = 1 << (32 - __builtin_clz(unsigned(n + m - 2)));
	a.resize(z), b.resize(z);
	ntt<MOD>(a), ntt<MOD>(b);
	rep(i, z) a[i] = ui(ull(a[i]) * b[i] % MOD);
	reverse(1 + a.begin(), a.end());
	ntt<MOD>(a);
	ui iz = pw(ui(z), MOD - 2, MOD);
	a.resize(n + m - 1);
	for(ui &x : a) x = ui(ull(x) * iz % MOD);
	return a;
}

template <int P>
vector<mint<P>> conv(const vector<mint<P>> &a, const vector<mint<P>> &b){
	int n = a.size(), m = b.size();
	vector<ui> x(n), y(m);
	rep(i, n) x[i] = a[i].x;
	rep(i, m) y[i] = b[i].x;
	auto c = conv_raw<ui(P)>(x, y);
	int k = c.size();
	vector<mint<P>> r(k);
	rep(i, k) r[i] = mint<P>::raw(c[i]);
	return r;
}
