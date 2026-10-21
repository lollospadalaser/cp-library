#pragma once

struct IdxRec {
    static int& mx() { static int m = 0; return m; }
    static int rec(int i) { if (i > mx()) mx() = i; return i; }
};

// ---------------------------------------------------------------------------
// SegTreeInst<Info> — recursive segment tree, generalized "two structs + merge"
// style (ACL algebra, Yuhao-Yao ergonomics).
// Public methods use 0-based half-open ranges [l, r) (like ACL).
//
// You define ONE struct:
//   struct Info {
//       <fields>;
//       static Info e();                     // identity of +
//       Info operator+(const Info& o) const; // associative; commutativity NOT required
//   };
// Contract: e() must be a true neutral element: x + e() == e() + x == x,
// and Info must be default-constructible (used only to allocate storage).
//
// Methods (all O(log n) except where noted):
//   SegTreeInst<Info> t(n);                        // all elements = e()      O(n)
//   SegTreeInst<Info> t(const vector<Info>& a);
//   t.set(p, x);  t.get(p);  t.prod(l, r);  t.all_prod();  t.size();
//   t.max_right(l, f);  t.min_left(r, f);      // segment-tree binary search, O(log n)
//
// Binary-search contract (same as ACL). f must have no side effects,
// f(Info::e()) == true, and be monotone in the direction the search grows the
// range: max_right extends to the RIGHT, min_left to the LEFT (once f turns
// false, it must stay false; e.g. "prefix sum < X" is only valid with
// non-negative values, and "<=" on strings only works for max_right).
//   max_right(l, f) returns r in [l, n] such that f(prod(l, r)) == true and
//       (r == n || f(prod(l, r + 1)) == false). r == l is possible.
//       I.e. the largest r with f(prod(l, r)) true — "first element that breaks it".
//   min_left(r, f)  symmetric: smallest l in [0, r] with f(prod(l, r)) true.
// ---------------------------------------------------------------------------
#include <cassert>
#include <vector>

template <class Info>
class SegTreeInst {
    int n = 0;
    std::vector<Info> t;

    void pull(int i) { (IdxRec::rec(i), t[i]) = (IdxRec::rec(i << 1), t[i << 1]) + (IdxRec::rec(i << 1 | 1), t[i << 1 | 1]); }

    void build(int i, int l, int r, const std::vector<Info>& a) {
        if (l == r) { (IdxRec::rec(i), t[i]) = a[l]; return; }
        int mid = (l + r) >> 1;
        build(i << 1, l, mid, a);
        build(i << 1 | 1, mid + 1, r, a);
        pull(i);
    }

    void update(int i, int l, int r, int p, const Info& x) {
        if (l == r) { (IdxRec::rec(i), t[i]) = x; return; }
        int mid = (l + r) >> 1;
        if (p <= mid) update(i << 1, l, mid, p, x);
        else update(i << 1 | 1, mid + 1, r, p, x);
        pull(i);
    }

    // ql, qr inclusive; assumes overlap with [l, r]
    Info query(int i, int l, int r, int ql, int qr) const {
        if (ql <= l && r <= qr) return (IdxRec::rec(i), t[i]);
        int mid = (l + r) >> 1;
        if (qr <= mid) return query(i << 1, l, mid, ql, qr);
        if (ql > mid) return query(i << 1 | 1, mid + 1, r, ql, qr);
        return query(i << 1, l, mid, ql, qr) + query(i << 1 | 1, mid + 1, r, ql, qr);
    }

public:
    explicit SegTreeInst(int n_) : n(n_) {
        assert(n >= 1);
        t.assign(4 * n + 5, Info::e());
    }

    explicit SegTreeInst(const std::vector<Info>& a) : n((int)a.size()) {
        assert(n >= 1);
        t.assign(4 * n + 5, Info::e());
        build(1, 0, n - 1, a);
    }

    int size() const { return n; }
    Info all_prod() const { return (IdxRec::rec(1), t[1]); }

    void set(int p, const Info& x) {
        assert(0 <= p && p < n);
        update(1, 0, n - 1, p, x);
    }

    Info get(int p) const {
        assert(0 <= p && p < n);
        return query(1, 0, n - 1, p, p);
    }

    Info prod(int l, int r) const {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return Info::e();
        return query(1, 0, n - 1, l, r - 1);
    }

    // largest r in [l, n] with f(prod(l, r)) true
    template <class F>
    int max_right(int l, F f) const {
        assert(0 <= l && l <= n);
        assert(f(Info::e()));
        if (l == n) return n;
        int res = n;
        bool found = false;
        Info acc = Info::e();
        auto dfs = [&](auto& dfs, int i, int nl, int nr) -> void {
            if (found || nr < l) return;
            if (l <= nl) {                          // whole node is a candidate block
                Info cand = acc + (IdxRec::rec(i), t[i]);
                if (f(cand)) { acc = cand; return; }
                if (nl == nr) { res = nl; found = true; return; }
                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1, nl, mid);
                if (found) return;
                dfs(dfs, i << 1 | 1, mid + 1, nr);
                return;
            }
            int mid = (nl + nr) >> 1;               // l splits this node
            if (l <= mid) { dfs(dfs, i << 1, nl, mid); if (found) return; }
            dfs(dfs, i << 1 | 1, mid + 1, nr);
        };
        dfs(dfs, 1, 0, n - 1);
        return res;
    }

    // smallest l in [0, r] with f(prod(l, r)) true
    template <class F>
    int min_left(int r, F f) const {
        assert(0 <= r && r <= n);
        assert(f(Info::e()));
        if (r == 0) return 0;
        int res = 0;
        bool found = false;
        Info acc = Info::e();
        const int R = r - 1;
        auto dfs = [&](auto& dfs, int i, int nl, int nr) -> void {
            if (found || nl > R) return;
            if (nr <= R) {                          // whole node is a candidate block
                Info cand = (IdxRec::rec(i), t[i]) + acc;
                if (f(cand)) { acc = cand; return; }
                if (nl == nr) { res = nl + 1; found = true; return; }
                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1 | 1, mid + 1, nr);
                if (found) return;
                dfs(dfs, i << 1, nl, mid);
                return;
            }
            int mid = (nl + nr) >> 1;               // R splits this node
            if (R > mid) { dfs(dfs, i << 1 | 1, mid + 1, nr); if (found) return; }
            dfs(dfs, i << 1, nl, mid);
        };
        dfs(dfs, 1, 0, n - 1);
        return res;
    }
};
