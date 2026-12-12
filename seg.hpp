#pragma once
// segtree<info> — one flat 2*size array, no recursion, no 4n storage. Half as much memory as the
// classic recursive tree and 2-4x faster (point updates 4x, queries 2x: measured, see README.md).
// Define:  struct info { ...; static info e(); info operator+(const info& o) const; };
//   e() = summary of an empty range (sum: 0, min: +INF);  + merges two adjacent ranges.
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
// Same skeleton as lazy_seg.hpp, which only adds the tag bookkeeping: same members, same ctors,
// same method order (set, get, prod, all_prod, max_right, min_left).
#include <algorithm>
#include <cstdlib>
#include "macros.hpp"

template<class info>
struct segtree{
	int n, size;
	vector<info> t;                 // n = logical size; size = 2^ceil(log2 n); leaves at [size, size+n)
	// t has 2*size entries: t[0] unused, t[1] = root, t[size + i] = a[i], padding leaves = e().

	segtree(int n) : n(n){                                          // optional
		size = 1;
		while(size < n)
			size <<= 1;
		t.assign(2 * size, info::e());
	}
	segtree(const vector<info> &a) : segtree((int)a.size()){
		rep(i, n)
			t[size + i] = a[i];
		for(int i = size - 1; i >= 1; i--)
			t[i] = t[i << 1] + t[i << 1 | 1];
	}
	void set(int p, const info &x){                                 // optional
		t[p += size] = x;
		for(p >>= 1; p; p >>= 1)
			t[p] = t[p << 1] + t[p << 1 | 1];
	}
	info get(int p) const{                                          // optional
		return t[p + size];
	}
	info prod(int l, int r) const{                                  // [l, r)
		l = max(l, 0), r = min(r, n);
		if(l >= r)
			return info::e();
		info a = info::e(), b = info::e();
		for(l += size, r += size; l < r; l >>= 1, r >>= 1){
			if(l & 1)
				a = a + t[l++];
			if(r & 1)
				b = t[--r] + b;
		}
		return a + b;
	}
	info all_prod() const{ return t[1]; }                           // optional

	template<class F> int max_right(int l, F f) const{              // optional
		if(l < 0)
			l = 0;
		if(l >= n)
			return n;
		info sm = info::e();
		l += size;
		do {
			while(!(l & 1))
				l >>= 1;
			if(!f(sm + t[l])){
				while(l < size){
					l <<= 1;
					if(f(sm + t[l]))
						sm = sm + t[l++];
				}
				return l - size;
			}
			sm = sm + t[l++];
		} while((l & -l) != l);
		return n;
	}
	template<class F> int min_left(int r, F f) const{               // optional
		if(r > n)
			r = n;
		if(r <= 0)
			return 0;
		info sm = info::e();
		r += size;
		do {
			--r;
			while(r > 1 && (r & 1))
				r >>= 1;
			if(!f(t[r] + sm)){
				while(r < size){
					r = r << 1 | 1;
					if(f(t[r] + sm))
						sm = t[r--] + sm;
				}
				return r + 1 - size;
			}
			sm = t[r] + sm;
		} while((r & -r) != r);
		return 0;
	}
};
