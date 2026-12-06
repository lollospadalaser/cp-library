#pragma once
// tests/poly_alias.hpp — TEST SCAFFOLDING ONLY, not part of the library.
// poly.hpp dropped these one-line wrappers (they were pure plumbing: poly_mul(a,b) == a * b), so the
// stress tests keep their own copies to stay readable. If you are pasting a header into a contest, you
// do not need this file: write a * b, a.inv(n), a.pow(k, n).
#include "poly.hpp"
#include "poly3.hpp"

template<int P> poly<P> poly_mul(const vector<mint<P>> &a, const vector<mint<P>> &b){ return poly<P>(a) * poly<P>(b); }
template<int P> poly<P> poly_add(const vector<mint<P>> &a, const vector<mint<P>> &b){ return poly<P>(a) + poly<P>(b); }
template<int P> poly<P> poly_sub(const vector<mint<P>> &a, const vector<mint<P>> &b){ return poly<P>(a) - poly<P>(b); }
template<int P> poly<P> poly_trim(const vector<mint<P>> &a){ return poly<P>(a).trim(); }
template<int P> poly<P> poly_deriv(const vector<mint<P>> &a){ return poly<P>(a).deriv(); }
template<int P> poly<P> poly_integ(const vector<mint<P>> &a){ return poly<P>(a).integ(); }
template<int P> poly<P> poly_inv(const vector<mint<P>> &a, int k){ return poly<P>(a).inv(k); }
template<int P> poly<P> poly_pow(const vector<mint<P>> &a, long long k, int len){ return poly<P>(a).pow(k, len); }
template<int P> mint<P> poly_eval(const vector<mint<P>> &a, mint<P> x){ return poly<P>(a).eval(x); }

// poly3 shims, same reason: p_mul(a, b, m) is a * b once both carry the modulus.
inline vector<int> p_mul(const vector<int> &a, const vector<int> &b, int m){ return poly3(a, m) * poly3(b, m); }
inline vector<int> p_add(const vector<int> &a, const vector<int> &b, int m){ return poly3(a, m) + poly3(b, m); }
inline vector<int> p_sub(const vector<int> &a, const vector<int> &b, int m){ return poly3(a, m) - poly3(b, m); }
inline vector<int> p_trim(const vector<int> &a, int m){ return poly3(a, m).trim(); }
inline int p_eval(const vector<int> &a, int x, int m){ return poly3(a, m).eval(x); }
inline vector<int> p_deriv(const vector<int> &a, int m){ return poly3(a, m).deriv(); }
inline vector<int> p_integ(const vector<int> &a, int m){ return poly3(a, m).integ(); }
inline vector<int> p_inv(const vector<int> &a, int n, int m){ return poly3(a, m).inv(n); }
inline vector<int> p_pow(const vector<int> &a, long long k, int n, int m){ return poly3(a, m).pow(k, n); }
