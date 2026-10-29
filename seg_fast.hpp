#pragma once
// SegTree<Info> — iterative (ACL-style) edition: one flat 2*size array, no recursion, no 4n storage.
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
    int n, size; vector<Info> t;   // n = logical size; size = 2^ceil(log2 n); leaves at [size, size+n)
    // t has 2*size entries: t[0] unused, t[1] = root, t[size + i] = a[i], padding leaves = e().

    SegTree(int n) : n(n) {                                          // optional
        assert(n >= 1);
        size = 1; while (size < n) size <<= 1;
        t.assign(2 * size, Info::e());
    }
    SegTree(const vector<Info>& a) : n(a.size()) {
        assert(n >= 1);
        size = 1; while (size < n) size <<= 1;
        t.assign(2 * size, Info::e());
        for (int i = 0; i < n; i++) t[size + i] = a[i];
        for (int i = size - 1; i >= 1; i--) t[i] = t[i << 1] + t[i << 1 | 1];
    }
    void set(int p, const Info& x) {                                 // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        t[p += size] = x;
        for (p >>= 1; p; p >>= 1) t[p] = t[p << 1] + t[p << 1 | 1];
    }
    Info get(int p) const {                                          // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        return t[p + size];
    }
    Info prod(int l, int r) const {                                  // [l, r)
        l = max(l, 0), r = min(r, n);
        if (l >= r) return Info::e();
        Info a = Info::e(), b = Info::e();
        for (l += size, r += size; l < r; l >>= 1, r >>= 1) {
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
        l += size;
        do {
            while (!(l & 1)) l >>= 1;
            if (!f(sm + t[l])) {
                while (l < size) { l <<= 1; if (f(sm + t[l])) sm = sm + t[l++]; }
                return l - size;
            }
            sm = sm + t[l++];
        } while ((l & -l) != l);
        return n;
    }
    template <class F> int min_left(int r, F f) const {              // optional
        if (r > n) r = n;
        if (r <= 0) return 0;
        Info sm = Info::e();
        r += size;
        do {
            --r;
            while (r > 1 && (r & 1)) r >>= 1;
            if (!f(t[r] + sm)) {
                while (r < size) { r = r << 1 | 1; if (f(t[r] + sm)) sm = t[r--] + sm; }
                return r + 1 - size;
            }
            sm = t[r] + sm;
        } while ((r & -r) != r);
        return 0;
    }
};
