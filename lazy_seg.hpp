#pragma once
// lazyseg<Info, Tag> — one flat 2*size layout, no recursion, storage 2*size with size = smallest
// power of two >= n (the classic recursive tree needs 4n). All ranges are 0-based half-open [l, r).
// Same skeleton as seg.hpp on purpose: same members, same ctors, same method order (set, get, prod,
// all_prod, max_right, min_left). The delta is six helpers and the two apply() overloads at the end,
// so writing this after segtree is "the structure you already know plus those".
// Define Tag:  static Tag id();  static Tag compose(const Tag& f, const Tag& g);   // f∘g: apply g first
// Define Info: static Info e();  Info operator+(const Info& o) const;
//              static Info map(const Tag& f, const Info& x, int l, int r);  // [l, r) like everything else; len = r - l
//   id() = do-nothing tag;  compose = combine two pending tags;  e() = empty-range summary;
//   map = how a pending tag changes a node's summary. Everything else: see README.md.
// Members marked "optional" can be deleted if unused.
#include <algorithm>
#include <cstdlib>
#include "macros.hpp"

template<class Info, class Tag>
struct lazyseg{
	int n, size, lg;                // seg.hpp has n, size; lg = log2(size), the depth of the push paths
	vector<Info> t;
	vector<Tag> z;                  // t[1] = root, t[size + i] = element i, z[k] = pending tag of node k < size

	lazyseg(int n) : n(n){                                                          // optional
		size = 1, lg = 0;
		while(size < n)
			size <<= 1, lg++;
		t.assign(2 * size, Info::e());
		z.assign(size, Tag::id());
	}
	lazyseg(const vector<Info> &a) : lazyseg(sz(a)){
		rep(i, n)
			t[size + i] = a[i];
		for(int k = size - 1; k >= 1; k--)
			update(k);
	}

	// ---- the six helpers seg.hpp does not have: they keep the pending tags consistent ----
	void update(int k){ t[k] = t[k << 1] + t[k << 1 | 1]; }
	void app(int k, int l, int w, const Tag &f){
		t[k] = Info::map(f, t[k], l, l + w);
		if(k < size)
			z[k] = Tag::compose(f, z[k]);
	}
	void push(int k, int l, int w){
		Tag f = z[k];
		int h = w >> 1;
		app(k << 1, l, h, f);
		app(k << 1 | 1, l + h, h, f);
		z[k] = Tag::id();
	}
	void push_path(int p){
		for(int i = lg; i >= 1; i--){
			int k = p >> i;
			push(k, (k << i) - size, 1 << i);
		}
	}
	void push_range(int l, int r){
		for(int i = lg; i >= 1; i--){
			if(((l >> i) << i) != l){
				int k = l >> i;
				push(k, (k << i) - size, 1 << i);
			}
			if(((r >> i) << i) != r){
				int k = (r - 1) >> i;
				push(k, (k << i) - size, 1 << i);
			}
		}
	}
	void pull_range(int l, int r){
		for(int i = 1; i <= lg; i++){
			if(((l >> i) << i) != l)
				update(l >> i);
			if(((r >> i) << i) != r)
				update((r - 1) >> i);
		}
	}

	// ---- from here down: same order and signatures as seg.hpp, with a push of the visited paths ----
	void set(int p, const Info &x){                                                 // optional
		if(unsigned(p) >= unsigned(n))
			abort();
		p += size, push_path(p), t[p] = x;
		for(int i = 1; i <= lg; i++)
			update(p >> i);
	}
	Info get(int p){                                                                // optional
		if(unsigned(p) >= unsigned(n))
			abort();
		return prod(p, p + 1);
	}
	Info prod(int l, int r){                                  // [l, r); pushes pending tags
		l = max(l, 0), r = min(r, n);
		if(l >= r)
			return Info::e();
		l += size, r += size, push_range(l, r);
		Info a = Info::e(), b = Info::e();
		while(l < r){
			if(l & 1)
				a = a + t[l++];
			if(r & 1)
				b = t[--r] + b;
			l >>= 1, r >>= 1;
		}
		return a + b;
	}
	Info all_prod() const{ return t[1]; }                                           // optional

	template<class F> int max_right(int l, F f){                                    // optional
		if(l < 0)
			l = 0;
		if(l >= n)
			return n;
		int p = l + size, w = 1;
		push_path(p);
		Info sm = Info::e();
		do {
			while(!(p & 1))
				p >>= 1, w <<= 1;
			if(!f(sm + t[p])){
				while(p < size){
					push(p, p * w - size, w), p <<= 1, w >>= 1;
					if(f(sm + t[p]))
						sm = sm + t[p], p++;
				}
				return min(p - size, n);
			}
			sm = sm + t[p], p++;
		} while((p & -p) != p);
		return n;
	}
	template<class F> int min_left(int r, F f){                                     // optional
		if(r > n)
			r = n;
		if(r <= 0)
			return 0;
		int p = r + size, w = 1;
		push_path(p - 1);
		Info sm = Info::e();
		do {
			p--;
			while(p > 1 && (p & 1))
				p >>= 1, w <<= 1;
			if(!f(t[p] + sm)){
				while(p < size){
					push(p, p * w - size, w), p = p << 1 | 1, w >>= 1;
					if(f(t[p] + sm))
						sm = t[p] + sm, p--;
				}
				return max(min(p + 1 - size, n), 0);
			}
			sm = t[p] + sm;
		} while((p & -p) != p);
		return 0;
	}

	// ---- what seg.hpp does not have at all: a tag applied to a range ----
	void apply(int l, int r, const Tag &f){
		l = max(l, 0), r = min(r, n);
		if(l >= r)
			return;
		l += size, r += size, push_range(l, r);
		int l0 = l, r0 = r, w = 1;
		while(l < r){
			if(l & 1)
				app(l, l * w - size, w, f), l++;
			if(r & 1)
				--r, app(r, r * w - size, w, f);
			l >>= 1, r >>= 1, w <<= 1;
		}
		pull_range(l0, r0);
	}
	void apply(int p, const Tag &f){                                                // optional
		if(unsigned(p) >= unsigned(n))
			abort();
		p += size, push_path(p), t[p] = Info::map(f, t[p], p - size, p - size + 1);
		for(int i = 1; i <= lg; i++)
			update(p >> i);
	}
};
