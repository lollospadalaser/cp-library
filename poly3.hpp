#pragma once
// poly3.hpp — polynomials modulo a prime that is NOT NTT-friendly (1e9+7, a modulus read from the
// input, ...).  Every product is conv_arb: three NTTs + CRT, so ~3-4x the cost of poly.hpp.
//   Poly3 a({1, 2, 3}, 1000000007);  a.inv(n)  a.pow(k, n)
// All operations stay in [0, m); mixing two objects with different m is a caller bug, and every
// operation needs n < m (a coefficient index must be invertible for integ/inv).
#include "conv3.hpp"
#include "macros.hpp"
#include <utility>

inline int p_addm(int a, int b, int m){ long long s = (long long)a + b; return int(s >= m ? s - m : s); }
inline int p_subm(int a, int b, int m){ long long s = (long long)a - b; return int(s < 0 ? s + m : s); }
inline int p_mulm(int a, int b, int m){ return int((long long)a * b % m); }
inline int p_invm(int a, int m){ return int(a <= 1 ? a : m - (long long)(m / a) * p_invm(m % a, m) % m); }

struct Poly3 : vector<int>{
	int m;
	explicit Poly3(int mod) : m(mod){}
	Poly3(const vector<int> &v, int mod) : vector<int>(v), m(mod){}
	int n() const { return sz(*this); }
	Poly3 modxk(int k) const { return Poly3(vector<int>(begin(), begin() + min(n(), k)), m); }
	Poly3 trim() const{
		Poly3 r = *this;
		while(!r.empty() && r.back() == 0)
			r.pop_back();
		return r;
	}
	Poly3 &operator+=(const Poly3 &o){
		if(n() < sz(o))
			resize(sz(o));
		rep(i, sz(o))
			(*this)[i] = p_addm((*this)[i], o[i], m);
		return *this;
	}
	Poly3 &operator-=(const Poly3 &o){
		if(n() < sz(o))
			resize(sz(o));
		rep(i, sz(o))
			(*this)[i] = p_subm((*this)[i], o[i], m);
		return *this;
	}
	Poly3 &operator*=(const Poly3 &o){
		*this = Poly3(conv_arb(*this, o, m), m);
		return *this;
	}
	Poly3 &operator*=(int k){
		rep(i, n())
			(*this)[i] = p_mulm((*this)[i], k % m, m);
		return *this;
	}
	friend Poly3 operator+(Poly3 a, const Poly3 &b){ return a += b; }
	friend Poly3 operator-(Poly3 a, const Poly3 &b){ return a -= b; }
	friend Poly3 operator*(Poly3 a, const Poly3 &b){ return a *= b; }
	friend Poly3 operator*(Poly3 a, int k){ return a *= k; }
	int eval(int x) const{
		long long r = 0;
		for(int i = n() - 1; i >= 0; i--)
			r = (r * x + (*this)[i]) % m;
		return int(r);
	}
	Poly3 deriv() const{
		Poly3 r(vector<int>(max(n() - 1, 0)), m);
		rep(i, n() - 1)
			r[i] = p_mulm((*this)[i + 1], (int)((i + 1) % m), m);
		return r;
	}
	Poly3 integ() const{
		Poly3 r(vector<int>(n() + 1), m);
		rep(i, n())
			r[i + 1] = p_mulm((*this)[i], p_invm((int)((i + 1) % m), m), m);
		return r;
	}
	Poly3 inv(int k = 0) const{
		if(!k)
			k = n();
		Poly3 r(vector<int>{p_invm((*this)[0], m)}, m);
		for(int s = 1; s < k; s <<= 1){
			int len = min(2 * s, k);
			Poly3 u = (r * modxk(len)).modxk(len);
			rep(i, sz(u))
				u[i] = u[i] ? m - u[i] : 0;
			u[0] = p_addm(u[0], 2, m);
			r = (r * u).modxk(len);
		}
		return r.modxk(k);
	}
	Poly3 pow_bin(unsigned long long k, int len) const{
		Poly3 r(vector<int>{1}, m), b = modxk(len);
		for(; k; k >>= 1){
			if(k & 1)
				r = (r * b).modxk(len);
			if(k >> 1)
				b = (b * b).modxk(len);
		}
		r.resize(len);
		return r;
	}
	Poly3 pow(long long k, int len) const{
		if(len <= 0)
			return Poly3(vector<int>{}, m);
		if(k < 0)
			return inv(len).pow_bin(0ULL - (unsigned long long)k, len);
		return pow_bin((unsigned long long)k, len);
	}
};

// names used by older code / by poly3_extra.hpp
inline vector<int> p_mul(const vector<int> &a, const vector<int> &b, int m){ return Poly3(a, m) * Poly3(b, m); }
inline vector<int> p_add(const vector<int> &a, const vector<int> &b, int m){ return Poly3(a, m) + Poly3(b, m); }
inline vector<int> p_sub(const vector<int> &a, const vector<int> &b, int m){ return Poly3(a, m) - Poly3(b, m); }
inline vector<int> p_trim(const vector<int> &a, int m){ return Poly3(a, m).trim(); }
inline int p_eval(const vector<int> &a, int x, int m){ return Poly3(a, m).eval(x); }
inline vector<int> p_deriv(const vector<int> &a, int m){ return Poly3(a, m).deriv(); }
inline vector<int> p_integ(const vector<int> &a, int m){ return Poly3(a, m).integ(); }
inline vector<int> p_inv(const vector<int> &a, int n, int m){ return Poly3(a, m).inv(n); }
inline vector<int> p_pow(const vector<int> &a, long long k, int n, int m){ return Poly3(a, m).pow(k, n); }
