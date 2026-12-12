#pragma once
#include <chrono>
#include <random>
#include <type_traits>
#include "mint.hpp"
#include "macros.hpp"

// Random-base DOUBLE polynomial hash: two prime moduli carried in one value, so == is one compare.
// The base is drawn once per process: values are comparable within a run, never across runs.
template <int P, int Q> struct hpair {
	mint<P> a;
	mint<Q> b;
	hpair(ull x = 0) : a(x % P), b(x % Q){}
	hpair(mint<P> x, mint<Q> y) : a(x), b(y){}
	friend hpair operator+(hpair x, hpair y){ return {x.a + y.a, x.b + y.b}; }
	friend hpair operator-(hpair x, hpair y){ return {x.a - y.a, x.b - y.b}; }
	friend hpair operator*(hpair x, hpair y){ return {x.a * y.a, x.b * y.b}; }
	friend bool operator==(hpair x, hpair y){ return x.a == y.a && x.b == y.b; }
	friend bool operator!=(hpair x, hpair y){ return !(x == y); }
};

// Elements: string / vc / vi, values non-negative and below BOTH moduli. Query: get(l, r) on [l, r).
template <int P = 1000000007, int Q = 1000000009> struct hashes {
	using u = hpair<P, Q>;

	u b;
	vector<u> h, pw;
	template <class T> hashes(const T &s) : b(rnd()), h((int)s.size() + 1), pw((int)s.size() + 1){
		pw[0] = 1;
		rep(i, (int)s.size()){
			h[i + 1] = h[i] * b + u((ull)(make_unsigned_t<typename T::value_type>)s[i]);
			pw[i + 1] = pw[i] * b;
		}
	}
	hashes(const char *s) : hashes(string(s)){}
	u get(int l, int r) const{ return h[r] - h[l] * pw[r - l]; } // [l, r)
	static u rnd(){
		static u v = []{
			mt19937_64 g(chrono::steady_clock::now().time_since_epoch().count());
			return u(ull(g() % (P - 3) + 2), ull(g() % (Q - 3) + 2));
		}();
		return v;
	}
};
