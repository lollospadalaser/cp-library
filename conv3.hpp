#pragma once
// conv3.hpp — convolution when the modulus is NOT friendly, plus exact integer convolution.
//   conv_arb(a, b, mod): any prime mod (1e9+7, 1e9+9, a modulus read from input, ...). Runs three
//     NTTs under 998244353, 167772161, 469762049 and rebuilds each coefficient with CRT.
//     Needs   |coefficient| < 3.9e25 (the CRT modulus / 2: with inputs in [-1e9, 1e9] that is
//     min(|a|,|b|) up to ~10^7) and   |a| + |b| - 1 <= 2^23.
//     Negative coefficients are handled: the CRT residue is mapped back into (-total/2, total/2].
//   conv_ll(a, b): exact integer convolution, no modulus; every result coefficient must fit in a
//     long long (9.2e18). Nothing guards that — a bigger coefficient comes back wrapped — so it is
//     for digit arrays and small coefficients, not for min(n,m) = 1e5 with values near 1e9.
//     The CRT itself is unique only while |coefficient| < total()/2 ~ 3.9e25, far past that bound.
//   e.g.  auto c = conv_arb(a, b, 1000000007);      // a, b are vector<int>
//         auto d = conv_ll(x, y);                   // x, y are vector<long long>
// Three times the work of conv(): only pay for it when the modulus forces you to.
#ifndef CONV_CORE_LOADED
#include "conv.hpp"
#endif
#include "macros.hpp"

struct garner{                                // rebuild one exact coefficient from three residues
	static const ui P1 = 998244353, P2 = 167772161, P3 = 469762049;   // 2^23, 2^25, 2^26
	ui i12, i012;                            // P1^-1 mod P2, (P1*P2)^-1 mod P3

	garner(){
		i12 = pw(garner::P1 % P2, P2 - 2, P2);
		i012 = pw(ui(ull(P1 % P3) * (P2 % P3) % P3), P3 - 2, P3);
	}
	__int128 operator()(ui r1, ui r2, ui r3) const{
		ull t1 = ull((r2 + P2 - r1 % P2) % P2) * i12 % P2;
		__int128 x12 = (__int128)r1 + (__int128)P1 * t1;                 // exact, mod P1*P2
		ull t2 = ull(ui((r3 + P3 - ui(x12 % P3)) % P3)) * i012 % P3;
		return x12 + (__int128)P1 * P2 * t2;                             // exact, mod P1*P2*P3
	}
	static __int128 total(){ return (__int128)P1 * P2 * P3; }             // the modulus of the CRT
	// The CRT answers a residue in [0, total); a convolution can be negative, so map it back into
	// (-total/2, total/2]. Without this, every negative coefficient comes back as ~1e26.
	static __int128 centered(__int128 v){ return v > total() / 2 ? v - total() : v; }
};

namespace conv_detail{
// values -> residues modulo the three NTT primes (sign-correct)
inline void residues(const vector<long long> &v, vector<ui> &r1, vector<ui> &r2, vector<ui> &r3){
	int n = (int)v.size();
	r1.assign(n, 0), r2.assign(n, 0), r3.assign(n, 0);
	rep(i, n){
		long long x = v[i];
		long long a = x % (long long)garner::P1, b = x % (long long)garner::P2, c = x % (long long)garner::P3;
		r1[i] = ui(a < 0 ? a + garner::P1 : a);
		r2[i] = ui(b < 0 ? b + garner::P2 : b);
		r3[i] = ui(c < 0 ? c + garner::P3 : c);
	}
}
}  // namespace conv_detail

namespace conv_detail {
// One NTT under a compile-time modulus: the friendly-prime fast path of conv_arb. This used to be the
// public conv(a, b, mod) overload; it only ever worked for these five primes, so it is an internal
// detail now instead of a function that aborts on anything else.
template<ui MOD> vector<int> friendly(const vector<int> &a, const vector<int> &b){
	const int m = int(MOD);
	vector<ui> x(a.size()), y(b.size());
	rep(i, (int)a.size()) x[i] = ui((a[i] % m + m) % m);
	rep(i, (int)b.size()) y[i] = ui((b[i] % m + m) % m);
	auto c = conv_raw<MOD>(x, y);
	return vector<int>(all(c));
}
}  // namespace conv_detail

// Convolution modulo any prime up to 2e9, friendly or not. Takes the modulus as long long so that a
// bigger one (2^61-1, 1e18+7, ...) is REFUSED instead of silently truncating to int and computing
// garbage: pass such moduli nowhere — either the answer fits in a long long (use conv_ll and reduce
// yourself) or you need a 64-bit NTT, which is a different implementation.
inline vector<int> conv_arb(const vector<int> &a, const vector<int> &b, long long mod64){
	if(a.empty() || b.empty()) return {};
	const int mod = int(mod64);
	if(mod == 998244353) return conv_detail::friendly<998244353>(a, b);      // friendly: one NTT, no CRT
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
	vector<int> out(c1.size());
	rep(i, (int)c1.size()){
		__int128 v = garner::centered(gar(c1[i], c2[i], c3[i]));
		long long r = (long long)(v % mod);
		out[i] = int(r < 0 ? r + mod : r);
	}
	return out;
}

// Exact integer convolution (no modulus).
inline vector<long long> conv_ll(const vector<long long> &a, const vector<long long> &b){
	if(a.empty() || b.empty()) return {};
	vector<ui> a1, a2, a3, b1, b2, b3;
	conv_detail::residues(a, a1, a2, a3);
	conv_detail::residues(b, b1, b2, b3);
	auto c1 = conv_raw<garner::P1>(a1, b1);
	auto c2 = conv_raw<garner::P2>(a2, b2);
	auto c3 = conv_raw<garner::P3>(a3, b3);
	garner gar;
	vector<long long> out(c1.size());
	rep(i, (int)c1.size()){
		__int128 v = garner::centered(gar(c1[i], c2[i], c3[i]));
		out[i] = (long long)v;
	}
	return out;
}
