#pragma once
// sparse table for min: O(n log n) build, O(1) query on [l, r).
#include "macros.hpp"

template<class T> struct spar{
	vector<vector<T>> t;
	spar(const vector<T> &a) : t{a}{
		int n = a.size();
		for(int k = 1; 1 << k <= n; k++){
			int len = n - (1 << k) + 1, half = 1 << (k - 1);
			t.pb(vector<T>(len));
			rep(i, len) t[k][i] = min(t[k - 1][i], t[k - 1][i + half]);
		}
	}
	T prod(int l, int r) const{
		int k = 31 - __builtin_clz(r - l);
		return min(t[k][l], t[k][r - (1 << k)]);
	}
};
