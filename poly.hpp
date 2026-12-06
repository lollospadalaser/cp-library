#pragma once
// poly.hpp — polynomials over mint<P>, P prime.  Core: +, -, * (convolution), scalar *, deriv, integ,
// eval, modxk, trim.  inv and pow are marked optional below; poly_extra.hpp adds divmod, sqrt, bostan_mori.
#ifndef CONV_CORE_LOADED
#include "conv.hpp"
#endif
#include "macros.hpp"
#include <utility>
#include <vector>

template<int P> struct Poly : vector<mint<P>>{
	using T = mint<P>;
	using base = vector<T>;
	using base::base;
	Poly(const base &v) : base(v){}
	int n() const { return sz(*this); }
	Poly modxk(int k) const { return Poly(this->begin(), this->begin() + min(n(), k)); }
	Poly trim() const {
		Poly r = *this;
		while(!r.empty() && r.back() == 0)
			r.pop_back();
		return r;
	}
	Poly &operator+=(const Poly &o){
		if(n() < sz(o))
			this->resize(sz(o));
		rep(i, sz(o))
			(*this)[i] += o[i];
		return *this;
	}
	Poly &operator-=(const Poly &o){
		if(n() < sz(o))
			this->resize(sz(o));
		rep(i, sz(o))
			(*this)[i] -= o[i];
		return *this;
	}
	Poly &operator*=(const Poly &o){
		*this = conv(*this, o);
		return *this;
	}
	Poly &operator*=(const T &k){
		for(auto &x : *this)
			x *= k;
		return *this;
	}
	friend Poly operator+(Poly a, const Poly &b){ return a += b; }
	friend Poly operator-(Poly a, const Poly &b){ return a -= b; }
	friend Poly operator*(Poly a, const Poly &b){ return a *= b; }
	friend Poly operator*(Poly a, const T &k){ return a *= k; }
	T eval(T x) const{
		T r = 0;
		for(int i = n(); i--;)
			r = r * x + (*this)[i];
		return r;
	}
	Poly deriv() const{
		Poly r(max(n() - 1, 0));
		rep(i, n() - 1)
			r[i] = (*this)[i + 1] * T((long long)i + 1);
		return r;
	}
	Poly integ() const{
		Poly r(n() + 1);
		rep(i, n())
			r[i + 1] = (*this)[i] * T((long long)i + 1).inv();
		return r;
	}
	// ---- optional: cut from here down if you do not use it ----
	Poly inv(int k = 0) const{
		if(!k)
			k = n();
		Poly r{T(1) / (*this)[0]};
		for(int m = 2; m < 2 * k; m <<= 1)
			r = (r * 2 - r * r * this->modxk(m)).modxk(m);
		return r.modxk(k);
	}
	Poly pow(long long k, int len) const{          // k >= 0; exactly len coefficients back
		Poly r{1}, b = this->modxk(len);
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
