#pragma once
// poly3.hpp — polynomials modulo a prime that is NOT NTT-friendly (1e9+7, a modulus read from the
// input, ...).  Every product is conv_arb: three NTTs + CRT, so ~3-4x the cost of poly.hpp.
// The core is +, -, *, scalar *, deriv, integ, eval, modxk, trim; inv and pow are marked optional.
//   Poly3 a({1, 2, 3}, 1000000007);  a.inv(n)  a.pow(k, n)
// All operations stay in [0, m); mixing two objects with different m is a caller bug, and every
// integ needs n < m (every coefficient index must be invertible); it aborts otherwise.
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
		if(n() >= m) abort();                            // coefficient i+1 must be invertible
		Poly3 r(vector<int>(n() + 1), m);
		rep(i, n())
			r[i + 1] = p_mulm((*this)[i], p_invm((int)((i + 1) % m), m), m);
		return r;
	}
	// ---- optional: cut from here down if you do not use it ----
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
	Poly3 pow(long long k, int len) const{          // k >= 0; exactly len coefficients back
		Poly3 r(vector<int>{1}, m), b = modxk(len);
		for(; k > 0; k >>= 1){
			if(k & 1)
				r = (r * b).modxk(len);
			if(k > 1)
				b = (b * b).modxk(len);
		}
		r.resize(len);
		return r;
	}
};
