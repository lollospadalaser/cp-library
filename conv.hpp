#pragma once
// conv.hpp — contest edition, SHORT. Convolution (polynomial multiplication) modulo a friendly prime.
//   Friendly = 2^k divides P-1 with 2^k >= |a| + |b| - 1. 998244353 = 119*2^23 + 1 (up to 2^23),
//   167772161, 469762049, 754974721, 1004535809 also work; 1e9+7 does NOT — that is conv3.hpp.
//   e.g.  auto c = conv(a, b);               // vector<mint<998244353>>, 4 13 22 15 for {1,2,3} * {4,5}
//         runtime modulus, any prime:  conv_arb(a, b, mod) in conv3.hpp
// Radix-2 with bit reversal and cached twiddles, the textbook version.
#include <algorithm>
#include <vector>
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
static void ntt(vector<ui> &a){                    // forward transform, twiddles cached per size
	int n = (int)a.size();
	static vector<ui> rt;
	if((int)rt.size() != n){
		rt.assign(n, 1);
		ui g = 2;
		while(pw(g, (MOD - 1) / 2, MOD) == 1)
			g++;                                     // order of g keeps the full 2-part
		ui w = pw(g, (MOD - 1) / n, MOD);
		reps(i, 1, n) rt[i] = ui(ull(rt[i - 1]) * w % MOD);
	}
	for(int i = 1, j = 0; i < n; i++){               // bit-reversal permutation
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
	int n = (int)a.size(), m = (int)b.size();
	if(!n || !m) return {};
	int z = 1 << (32 - __builtin_clz(unsigned(n + m - 2)));      // next power of two >= n+m-1
	a.resize(z), b.resize(z);
	ntt<MOD>(a), ntt<MOD>(b);
	rep(i, z) a[i] = ui(ull(a[i]) * b[i] % MOD);
	reverse(1 + a.begin(), a.end());               // inverse = reverse, forward, scale
	ntt<MOD>(a);
	ui iz = pw(ui(z), MOD - 2, MOD);
	a.resize(n + m - 1);
	for(ui &x : a) x = ui(ull(x) * iz % MOD);
	return a;
}

template <int P>
vector<mint<P>> conv(const vector<mint<P>> &a, const vector<mint<P>> &b){
	int n = (int)a.size(), m = (int)b.size();
	vector<ui> x(n), y(m);
	rep(i, n) x[i] = a[i].x;
	rep(i, m) y[i] = b[i].x;
	auto c = conv_raw<ui(P)>(x, y);
	int k = (int)c.size();
	vector<mint<P>> r(k);
	rep(i, k) r[i] = mint<P>::raw(c[i]);
	return r;
}
