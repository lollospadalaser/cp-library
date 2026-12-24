#pragma once
#ifndef CONV_CORE_LOADED
#include "conv.hpp"
#endif
#include "macros.hpp"

struct garner{
	static const ui P1 = 998244353, P2 = 167772161, P3 = 469762049;
	ui i12, i012;

	garner(){
		i12 = pw(garner::P1 % P2, P2 - 2, P2);
		i012 = pw(ui(ull(P1 % P3) * (P2 % P3) % P3), P3 - 2, P3);
	}
	__int128 operator()(ui r1, ui r2, ui r3) const{
		ull t1 = ull((r2 + P2 - r1 % P2) % P2) * i12 % P2;
		__int128 x12 = (__int128)r1 + (__int128)P1 * t1;
		ull t2 = ull(ui((r3 + P3 - ui(x12 % P3)) % P3)) * i012 % P3;
		return x12 + (__int128)P1 * P2 * t2;
	}
	static __int128 total(){ return (__int128)P1 * P2 * P3; }
	static __int128 centered(__int128 v){ return v > total() / 2 ? v - total() : v; }
};

namespace conv_detail{
inline void residues(const vector<long long> &v, vector<ui> &r1, vector<ui> &r2, vector<ui> &r3){
	int n = v.size();
	r1.assign(n, 0), r2.assign(n, 0), r3.assign(n, 0);
	rep(i, n){
		long long x = v[i];
		long long a = x % (long long)garner::P1, b = x % (long long)garner::P2, c = x % (long long)garner::P3;
		r1[i] = ui(a < 0 ? a + garner::P1 : a);
		r2[i] = ui(b < 0 ? b + garner::P2 : b);
		r3[i] = ui(c < 0 ? c + garner::P3 : c);
	}
}
}

namespace conv_detail {
template<ui MOD> vector<int> friendly(const vector<int> &a, const vector<int> &b){
	const int m = int(MOD);
	int n = a.size(), k = b.size();
	vector<ui> x(n), y(k);
	rep(i, n) x[i] = ui((a[i] % m + m) % m);
	rep(i, k) y[i] = ui((b[i] % m + m) % m);
	auto c = conv_raw<MOD>(x, y);
	return vector<int>(all(c));
}
}

inline vector<int> conv_arb(const vector<int> &a, const vector<int> &b, long long mod64){
	if(a.empty() || b.empty()) return {};
	const int mod = int(mod64);
	if(mod == 998244353) return conv_detail::friendly<998244353>(a, b);
	if(mod == 167772161) return conv_detail::friendly<167772161>(a, b);
	if(mod == 469762049) return conv_detail::friendly<469762049>(a, b);
	if(mod == 754974721) return conv_detail::friendly<754974721>(a, b);
	if(mod == 1004535809) return conv_detail::friendly<1004535809>(a, b);
	vector<long long> x(all(a)), y(all(b));
	vector<ui> a1, a2, a3, b1, b2, b3;
	conv_detail::residues(x, a1, a2, a3);
	conv_detail::residues(y, b1, b2, b3);
	auto c1 = conv_raw<garner::P1>(a1, b1);
	auto c2 = conv_raw<garner::P2>(a2, b2);
	auto c3 = conv_raw<garner::P3>(a3, b3);
	garner gar;
	int k = c1.size();
	vector<int> out(k);
	rep(i, k){
		__int128 v = garner::centered(gar(c1[i], c2[i], c3[i]));
		long long r = (long long)(v % mod);
		out[i] = int(r < 0 ? r + mod : r);
	}
	return out;
}

inline vector<long long> conv_ll(const vector<long long> &a, const vector<long long> &b){
	if(a.empty() || b.empty()) return {};
	vector<ui> a1, a2, a3, b1, b2, b3;
	conv_detail::residues(a, a1, a2, a3);
	conv_detail::residues(b, b1, b2, b3);
	auto c1 = conv_raw<garner::P1>(a1, b1);
	auto c2 = conv_raw<garner::P2>(a2, b2);
	auto c3 = conv_raw<garner::P3>(a3, b3);
	garner gar;
	int k = c1.size();
	vector<long long> out(k);
	rep(i, k){
		__int128 v = garner::centered(gar(c1[i], c2[i], c3[i]));
		out[i] = (long long)v;
	}
	return out;
}
