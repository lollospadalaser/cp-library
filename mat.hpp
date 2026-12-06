#pragma once
// mat.hpp — contest edition. mat<N> is an N x N matrix with O(N^3) multiplication and binary
//   exponentiation. You pick the size once, where you write it: mat<2>, mat<3>, mat<5>, ...
//   Elements are mint<> (= mint<1e9+7>) unless you pass another type as the second parameter.
//   e.g.  mat<2> F;  F[0][0] = F[0][1] = F[1][0] = 1;  cout << F.pow(n)[0][1];
//         A = A * B;   A *= B;   A = mat<2>::id();   A = B.tran();
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include "mint.hpp"
#include <cstdlib>
#include "macros.hpp"

template <int N, class T = mint<>>
struct mat {
	static_assert(N >= 1, "mat<N>: N must be at least 1");
	T a[N][N]{};

	constexpr T *operator[](int i){                        // optional
		return a[i];
	}
	constexpr const T *operator[](int i) const{            // optional
		return a[i];
	}
	static constexpr mat id(){
		mat r;
		for(int i = 0; i < N; i++) r.a[i][i] = 1;
		return r;
	}
	constexpr mat operator*(const mat &o) const {
		mat c;
		for(int i = 0; i < N; i++)
			for(int k = 0; k < N; k++){
				T t = a[i][k];
				for(int j = 0; j < N; j++) c.a[i][j] += t * o.a[k][j];
			}
		return c;
	}
	constexpr mat &operator*=(const mat &o){
		return *this = *this * o;
	}
	constexpr mat operator+(const mat &o) const {                          // optional
		mat c;
		for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) c.a[i][j] = a[i][j] + o.a[i][j];
		return c;
	}
	constexpr mat operator-(const mat &o) const {                          // optional
		mat c;
		for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) c.a[i][j] = a[i][j] - o.a[i][j];
		return c;
	}
	constexpr mat tran() const {                                           // optional
		mat c;
		for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) c.a[i][j] = a[j][i];
		return c;
	}
	constexpr mat pow(long long e) const {
		if(e < 0) abort();
		mat r = id(), b = *this;
		while(e){
			if(e & 1) r *= b;
			b *= b, e >>= 1;
		}
		return r;
	}
};
