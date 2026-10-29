#pragma once
// SegTree<Info> — iterative (ACL-style) edition: one flat 2*sz array, no recursion, no 4n storage.
// Drop-in replacement for seg.hpp: same type, same members, same semantics, half-open [l, r).
// Define:  struct Info { ...; static Info e(); Info operator+(const Info& o) const; };
//   e() = summary of an empty range (sum: 0, min: +INF);  + merges two adjacent ranges.
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <vector>
using namespace std;

template <class Info>
struct SegTree {
    int n, sz; vector<Info> t;   // n = logical size; sz = 2^ceil(log2 n); leaves at [sz, sz+n)
    // t has 2*sz entries: t[0] unused, t[1] = root, t[sz + i] = a[i], padding leaves = e().

    SegTree(int n) : n(n) {                                          // optional
        assert(n >= 1);
        sz = 1; while (sz < n) sz <<= 1;
        t.assign(2 * sz, Info::e());
    }
    SegTree(const vector<Info>& a) : n(a.size()) {
        assert(n >= 1);
        sz = 1; while (sz < n) sz <<= 1;
        t.assign(2 * sz, Info::e());
        for (int i = 0; i < n; i++) t[sz + i] = a[i];
        for (int i = sz - 1; i >= 1; i--) t[i] = t[i << 1] + t[i << 1 | 1];
    }
    void set(int p, const Info& x) {                                 // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        t[p += sz] = x;
        for (p >>= 1; p; p >>= 1) t[p] = t[p << 1] + t[p << 1 | 1];
    }
    Info get(int p) const {                                          // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        return t[p + sz];
    }
    Info prod(int l, int r) const {                                  // [l, r)
        l = max(l, 0), r = min(r, n);
        if (l >= r) return Info::e();
        Info a = Info::e(), b = Info::e();
        for (l += sz, r += sz; l < r; l >>= 1, r >>= 1) {
            if (l & 1) a = a + t[l++];
            if (r & 1) b = t[--r] + b;
        }
        return a + b;
    }
    Info all_prod() const { return t[1]; }                           // optional

    template <class F> int max_right(int l, F f) const {             // optional
        if (l < 0) l = 0;
        if (l >= n) return n;
        Info sm = Info::e();
        l += sz;
        do {
            while (!(l & 1)) l >>= 1;
            if (!f(sm + t[l])) {
                while (l < sz) { l <<= 1; if (f(sm + t[l])) sm = sm + t[l++]; }
                return l - sz;
            }
            sm = sm + t[l++];
        } while ((l & -l) != l);
        return n;
    }
    template <class F> int min_left(int r, F f) const {              // optional
        if (r > n) r = n;
        if (r <= 0) return 0;
        Info sm = Info::e();
        r += sz;
        do {
            --r;
            while (r > 1 && (r & 1)) r >>= 1;
            if (!f(t[r] + sm)) {
                while (r < sz) { r = r << 1 | 1; if (f(t[r] + sm)) sm = t[r--] + sm; }
                return r + 1 - sz;
            }
            sm = t[r] + sm;
        } while ((r & -r) != r);
        return 0;
    }
};
