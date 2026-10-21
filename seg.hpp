#pragma once
// SegTree<Info> — contest edition. All tree methods use half-open ranges [l, r).
// Define:  struct Info { ...; static Info e(); Info operator+(const Info& o) const; };
//   e() = summary of an empty range (sum: 0, min: +INF);  + merges two adjacent ranges.
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <vector>
using namespace std;

#define ls i << 1
#define rs i << 1 | 1
#define mid ((l + r) >> 1)
#define lson ls, l, mid
#define rson rs, mid + 1, r

template <class Info>
struct SegTree {
    int n; vector<Info> t;

    SegTree(int n) : n(n) { assert(n >= 1); t.assign(4 * n, Info::e()); }   // optional
    SegTree(const vector<Info>& a) : n(a.size()) {
        assert(n >= 1);
        t.assign(4 * n, Info::e());
        auto b = [&](auto& b, int i, int l, int r) {
            if (l == r) return void(t[i] = a[l]);
            b(b, lson), b(b, rson), t[i] = t[ls] + t[rs];
        };
        b(b, 1, 0, n - 1);
    }
    void set(int p, const Info& x) {                                 // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        auto f = [&](auto& f, int i, int l, int r) {
            if (l == r) return void(t[i] = x);
            if (p <= mid) f(f, lson); else f(f, rson);
            t[i] = t[ls] + t[rs];
        };
        f(f, 1, 0, n - 1);
    }
    Info get(int p) const {                                          // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        int i = 1, l = 0, r = n - 1;
        while (l < r) { int m = (l + r) >> 1; if (p <= m) i = i << 1, r = m; else i = i << 1 | 1, l = m + 1; }
        return t[i];
    }
    Info prod(int l, int r) const {                                  // [l, r)
        l = max(l, 0), r = min(r, n);
        if (l >= r) return Info::e();
        --r;
        auto f = [&](auto& f, int i, int a, int b) -> Info {
            if (l <= a && b <= r) return t[i];
            int m = (a + b) >> 1;
            if (r <= m) return f(f, i << 1, a, m);
            if (l > m) return f(f, i << 1 | 1, m + 1, b);
            return f(f, i << 1, a, m) + f(f, i << 1 | 1, m + 1, b);
        };
        return f(f, 1, 0, n - 1);
    }
    Info all_prod() const { return t[1]; }                           // optional

    template <class F> int max_right(int l, F f) const {             // optional
        if (l < 0) l = 0;
        if (l >= n) return n;
        int res = n; bool ok = false; Info acc = Info::e();
        auto g = [&](auto& g, int i, int a, int b) {
            if (ok || b < l) return;
            if (l <= a) {
                Info c = acc + t[i];
                if (f(c)) return void(acc = c);
                if (a == b) { res = a; ok = true; return; }
                int m = (a + b) >> 1;
                g(g, i << 1, a, m);
                if (ok) return;
                g(g, i << 1 | 1, m + 1, b);
                return;
            }
            int m = (a + b) >> 1;
            if (l <= m) { g(g, i << 1, a, m); if (ok) return; }
            g(g, i << 1 | 1, m + 1, b);
        };
        g(g, 1, 0, n - 1);
        return res;
    }
    template <class F> int min_left(int r, F f) const {              // optional
        if (r > n) r = n;
        if (r <= 0) return 0;
        int R = r - 1, res = 0; bool ok = false; Info acc = Info::e();
        auto g = [&](auto& g, int i, int a, int b) {
            if (ok || a > R) return;
            if (b <= R) {
                Info c = t[i] + acc;
                if (f(c)) return void(acc = c);
                if (a == b) { res = a + 1; ok = true; return; }
                int m = (a + b) >> 1;
                g(g, i << 1 | 1, m + 1, b);
                if (ok) return;
                g(g, i << 1, a, m);
                return;
            }
            int m = (a + b) >> 1;
            if (R > m) { g(g, i << 1 | 1, m + 1, b); if (ok) return; }
            g(g, i << 1, a, m);
        };
        g(g, 1, 0, n - 1);
        return res;
    }
};

#undef rson
#undef lson
#undef mid
#undef rs
#undef ls
