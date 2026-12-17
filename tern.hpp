#pragma once
// integer ternary search: an argmin of f over [l, r], where f is convex (its differences are
// non-decreasing); pass -f to maximise. O(log(r - l)) function evaluations.
#include "macros.hpp"

template <class T, class F> T tern(T l, T r, F f){
	while(r - l > 2){
		T m1 = l + (r - l) / 3, m2 = r - (r - l) / 3;
		if(f(m1) > f(m2)) l = m1;
		else r = m2;
	}
	T x = l;
	for(T i = l + 1; i <= r; i++) if(f(i) < f(x)) x = i;
	return x;
}
