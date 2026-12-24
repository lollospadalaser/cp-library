#pragma once
#include "mint.hpp"
#include "macros.hpp"

template <int N, class T = mint<>>
struct mat {
	T a[N][N]{};

	constexpr T *operator[](int i){ // optional
		return a[i];
	}
	constexpr const T *operator[](int i) const{ // optional
		return a[i];
	}
	static constexpr mat id(){
		mat r;
		rep(i, N) r.a[i][i] = 1;
		return r;
	}
	constexpr mat operator*(const mat &o) const{
		mat c;
		rep(i, N) rep(k, N){
			T t = a[i][k];
			rep(j, N) c.a[i][j] += t * o.a[k][j];
		}
		return c;
	}
	constexpr mat &operator*=(const mat &o){ return *this = *this * o; }
	constexpr mat operator+(const mat &o) const{ // optional
		mat c;
		rep(i, N) rep(j, N) c.a[i][j] = a[i][j] + o.a[i][j];
		return c;
	}
	constexpr mat operator-(const mat &o) const{ // optional
		mat c;
		rep(i, N) rep(j, N) c.a[i][j] = a[i][j] - o.a[i][j];
		return c;
	}
	constexpr mat tran() const{ // optional
		mat c;
		rep(i, N) rep(j, N) c.a[i][j] = a[j][i];
		return c;
	}
	constexpr mat pow(long long e) const{
		mat r = id(), b = *this;
		while(e > 0){
			if(e & 1) r *= b;
			b *= b, e >>= 1;
		}
		return r;
	}
};
