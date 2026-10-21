#pragma once
// LazySegTree<Info, Tag> — contest edition. All ranges are 0-based half-open [l, r).
// Define Tag:  static Tag id();  static Tag compose(const Tag& f, const Tag& g);   // f∘g: apply g first
// Define Info: static Info e();  Info operator+(const Info& o) const;
//              static Info map(const Tag& f, const Info& x, int l, int r);  // [l, r) like everything else; len = r - l
//   id() = do-nothing tag;  compose = combine two pending tags;  e() = empty-range summary;
//   map = how a pending tag changes a node's summary. Everything else: see README.md.
// Members marked "optional" can be deleted if unused.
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

template <class Info, class Tag>
struct LazySegTree {
    int n; vector<Info> t; vector<Tag> z;

    void app(int i, int l, int r, const Tag& f) { t[i] = Info::map(f, t[i], l, r + 1); z[i] = Tag::compose(f, z[i]); }
    void push(int i, int l, int r) { if (l != r) app(lson, z[i]), app(rson, z[i]), z[i] = Tag::id(); }

    LazySegTree(int n) : n(n) { assert(n >= 1); t.assign(4 * n, Info::e()); z.assign(4 * n, Tag::id()); }   // optional
    LazySegTree(const vector<Info>& a) : n(a.size()) {
        assert(n >= 1);
        t.assign(4 * n, Info::e()); z.assign(4 * n, Tag::id());
        auto b = [&](auto& b, int i, int l, int r) {
            if (l == r) return void(t[i] = a[l]);
            b(b, lson), b(b, rson), t[i] = t[ls] + t[rs];
        };
        b(b, 1, 0, n - 1);
    }
    void update(int i, int l, int r, int ql, int qr, const Tag& f) {   // ql..qr inclusive
        if (ql <= l && r <= qr) return app(i, l, r, f);
        push(i, l, r);
        if (ql <= mid) update(lson, ql, qr, f);
        if (qr > mid) update(rson, ql, qr, f);
        t[i] = t[ls] + t[rs];
    }
    void apply(int l, int r, const Tag& f) { l = max(l, 0), r = min(r, n); if (l < r) update(1, 0, n - 1, l, r - 1, f); }
    void apply(int p, const Tag& f) { assert(0 <= p && p < n); if (unsigned(p) >= unsigned(n)) abort(); update(1, 0, n - 1, p, p, f); }   // optional
    void set(int p, const Info& x) {                                                     // optional
        assert(0 <= p && p < n);
        if (unsigned(p) >= unsigned(n)) abort();
        auto f = [&](auto& f, int i, int l, int r) {
            if (l == r) return void(t[i] = x);
            push(i, l, r);
            if (p <= mid) f(f, lson); else f(f, rson);
            t[i] = t[ls] + t[rs];
        };
        f(f, 1, 0, n - 1);
    }
    Info prod(int l, int r) {                                  // [l, r); pushes pending tags
        l = max(l, 0), r = min(r, n);
        if (l >= r) return Info::e();
        --r;
        auto f = [&](auto& f, int i, int a, int b) -> Info {
            if (l <= a && b <= r) return t[i];
            push(i, a, b);
            int m = (a + b) >> 1;
            if (r <= m) return f(f, i << 1, a, m);
            if (l > m) return f(f, i << 1 | 1, m + 1, b);
            return f(f, i << 1, a, m) + f(f, i << 1 | 1, m + 1, b);
        };
        return f(f, 1, 0, n - 1);
    }
    Info get(int p) { assert(0 <= p && p < n); if (unsigned(p) >= unsigned(n)) abort(); return prod(p, p + 1); }   // optional
    Info all_prod() const { return t[1]; }                                               // optional

    template <class F> int max_right(int l, F f) {                                       // optional
        if (l < 0) l = 0;
        if (l >= n) return n;
        int res = n; bool ok = false; Info acc = Info::e();
        auto g = [&](auto& g, int i, int a, int b) {
            if (ok || b < l) return;
            if (l <= a) {
                Info c = acc + t[i];
                if (f(c)) return void(acc = c);
                if (a == b) { res = a; ok = true; return; }
                push(i, a, b);
                int m = (a + b) >> 1;
                g(g, i << 1, a, m);
                if (ok) return;
                g(g, i << 1 | 1, m + 1, b);
                return;
            }
            push(i, a, b);
            int m = (a + b) >> 1;
            if (l <= m) { g(g, i << 1, a, m); if (ok) return; }
            g(g, i << 1 | 1, m + 1, b);
        };
        g(g, 1, 0, n - 1);
        return res;
    }
    template <class F> int min_left(int r, F f) {                                        // optional
        if (r > n) r = n;
        if (r <= 0) return 0;
        int R = r - 1, res = 0; bool ok = false; Info acc = Info::e();
        auto g = [&](auto& g, int i, int a, int b) {
            if (ok || a > R) return;
            if (b <= R) {
                Info c = t[i] + acc;
                if (f(c)) return void(acc = c);
                if (a == b) { res = a + 1; ok = true; return; }
                push(i, a, b);
                int m = (a + b) >> 1;
                g(g, i << 1 | 1, m + 1, b);
                if (ok) return;
                g(g, i << 1, a, m);
                return;
            }
            push(i, a, b);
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
