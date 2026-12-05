#pragma once
// poly.hpp — polynomials over mint<P>, P prime.  Poly(p): +, -, *, scalar *, *, deriv, integ,
// inv, ln, exp, pow (mod x^n).  Free names poly_mul/inv/... at the bottom are one-line aliases.
// poly_mul keeps the sparse-pair route and poly_pow picks binary-vs-exp/ln by cost (both measured).
#include "conv.hpp"
#include "macros.hpp"
#include <utility>
#include <vector>

template<int P> struct Poly : vector<mint<P>>{
	using base = vector<mint<P>>;
	using base::base;
	Poly(const base &v) : base(v){}
	int n() const { return sz(*this); }
	Poly modxk(int k) const { return Poly(this->begin(), this->begin() + min(n(), k)); }
	Poly trim() const {
		Poly r = *this;
		while(!r.empty() && r.back() == mint<P>(0))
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
		int na = 0, nb = 0;
		for(auto &x : *this) na += x != mint<P>(0);
		for(auto &x : o) nb += x != mint<P>(0);
		Poly c;
		if(!na || !nb)
			c.resize(n() + sz(o) - 1);
		else if((long long)na * nb <= 8LL * (n() + sz(o))){
			vi ia, ib;
			rep(i, n())
				if((*this)[i] != mint<P>(0))
					ia.pb(i);
			rep(i, sz(o))
				if(o[i] != mint<P>(0))
					ib.pb(i);
			c.resize(n() + sz(o) - 1);
			for(int i : ia)
				for(int j : ib)
					c[i + j] += (*this)[i] * o[j];
		} else
			c = conv(*this, o);
		return *this = c;
	}
	Poly &operator*=(const mint<P> &k){
		for(auto &x : *this)
			x *= k;
		return *this;
	}
	friend Poly operator+(Poly a, const Poly &b){ return a += b; }
	friend Poly operator-(Poly a, const Poly &b){ return a -= b; }
	friend Poly operator*(Poly a, const Poly &b){ return a *= b; }
	friend Poly operator*(Poly a, const mint<P> &k){ return a *= k; }
	mint<P> eval(mint<P> x) const{
		mint<P> r = 0;
		for(int i = n(); i--;)
			r = r * x + (*this)[i];
		return r;
	}
	Poly deriv() const{
		Poly r(max(n() - 1, 0));
		rep(i, n() - 1)
			r[i] = (*this)[i + 1] * mint<P>((long long)i + 1);
		return r;
	}
	Poly integ() const{
		Poly r(n() + 1);
		rep(i, n())
			r[i + 1] = (*this)[i] * mint<P>((long long)i + 1).inv();
		return r;
	}
	Poly inv(int k = 0) const{
		if(!k)
			k = n();
		Poly r{mint<P>(1) / (*this)[0]};
		for(int m = 2; m < 2 * k; m <<= 1)
			r = (r * 2 - r * r * this->modxk(m)).modxk(m);
		return r.modxk(k);
	}
	Poly ln(int k = 0) const{
		if(!k)
			k = n();
		return (deriv() * inv(k)).modxk(k - 1).integ().modxk(k);
	}
	Poly exp(int k = 0) const{
		if(!k)
			k = n();
		Poly r{mint<P>(1)};
		for(int m = 2; m < 2 * k; m <<= 1)
			r = (r - r * (r.ln(m) - this->modxk(m)).modxk(m)).modxk(m);
		return r.modxk(k);
	}
	Poly pow_bin(unsigned long long k, int len) const{
		Poly r{mint<P>(1)}, b = this->modxk(len);
		for(; k; k >>= 1){
			if(k & 1)
				r = (r * b).modxk(len);
			if(k >> 1)
				b = (b * b).modxk(len);
		}
		return r.modxk(len);
	}
	Poly pow(long long k, int len) const{
		if(!len)
			return {};
		if(k < 0)
			return inv(len).pow_bin(0ULL - (unsigned long long)k, len);
		unsigned long long uk = (unsigned long long)k;
		bool dense = 2 * (this->trim().n() - 1) >= len;
		int bk = 0, pk = 0;
		for(unsigned long long x = uk; x; x >>= 1)
			++bk, pk += int(x & 1);
		int bn = 0;
		for(int x = len; x; x >>= 1)
			++bn;
		if(n() && (*this)[0] == mint<P>(1) && dense && bk + pk > bn){
			Poly l = ln(len);
			for(auto &x : l)
				x *= mint<P>(k);
			return l.exp(len);
		}
		return pow_bin(uk, len).modxk(len);
	}
};

template<int P> Poly<P> poly_mul(const vector<mint<P>> &a, const vector<mint<P>> &b){ return Poly<P>(a) * Poly<P>(b); }
template<int P> Poly<P> poly_add(const vector<mint<P>> &a, const vector<mint<P>> &b){ return Poly<P>(a) + Poly<P>(b); }
template<int P> Poly<P> poly_sub(const vector<mint<P>> &a, const vector<mint<P>> &b){ return Poly<P>(a) - Poly<P>(b); }
template<int P> Poly<P> poly_trim(const vector<mint<P>> &a){ return Poly<P>(a).trim(); }
template<int P> Poly<P> poly_deriv(const vector<mint<P>> &a){ return Poly<P>(a).deriv(); }
template<int P> Poly<P> poly_integ(const vector<mint<P>> &a){ return Poly<P>(a).integ(); }
template<int P> Poly<P> poly_inv(const vector<mint<P>> &a, int k){ return Poly<P>(a).inv(k); }
template<int P> Poly<P> poly_ln(const vector<mint<P>> &a, int k){ return Poly<P>(a).ln(k); }
template<int P> Poly<P> poly_exp(const vector<mint<P>> &a, int k){ return Poly<P>(a).exp(k); }
template<int P> Poly<P> poly_pow(const vector<mint<P>> &a, long long k, int len){ return Poly<P>(a).pow(k, len); }
template<int P> mint<P> poly_eval(const vector<mint<P>> &a, mint<P> x){ return Poly<P>(a).eval(x); }
template<int P> using poly = Poly<P>;
