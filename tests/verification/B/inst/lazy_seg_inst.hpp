#pragma once

struct IdxRec {
    static int& mx() { static int m = 0; return m; }
    static int rec(int i) { if (i > mx()) mx() = i; return i; }
};

// ---------------------------------------------------------------------------
// LazySegTreeInst<Info, Tag> — recursive lazy segment tree, "two structs, five
// functions" (ACL algebra, Yuhao-Yao ergonomics).
// Public methods use 0-based half-open ranges [l, r) (like ACL).
//
// You define:
//   struct Tag {
//       <fields>;
//       static Tag id();                                  // neutral tag
//       static Tag compose(const Tag& f, const Tag& g);   // f∘g — "g is applied first"
//   };
//   struct Info {
//       <fields>;
//       static Info e();                                  // identity of +
//       Info operator+(const Info& o) const;              // associative; commutativity NOT required
//       static Info map(const Tag& f, const Info& x, int l, int r);   // f(x)
//   };
//
// map() receives the node's INCLUSIVE bounds l..r, so the node covers
// (r - l + 1) elements. E.g. for range-add + range-sum:
//       map:  x.sum + f.add * (r - l + 1)
// (The half-open [l, r) convention only applies to the public tree methods,
//  not to map.)
//
// The five functions must satisfy (this is what makes laziness correct):
//   compose(f, g) applies g first, then f.
//   map(id(), x, l, r) == x
//   map(f, map(g, x, l, r), l, r) == map(compose(f, g), x, l, r)
//   map(f, x + y, l1, r2) == map(f, x, l1, r1) + map(f, y, r1 + 1, r2)   (homomorphism)
// Info must be default-constructible (storage allocation only).
//
// Methods (all O(log n)):
//   LazySegTreeInst<Info, Tag> t(n); / t(const vector<Info>& a);
//   t.set(p, x);  t.get(p);  t.prod(l, r);  t.all_prod();  t.size();
//   t.apply(p, f);  t.apply(l, r, f);
//   t.max_right(l, f);  t.min_left(r, f);     // binary search (see seg.hpp for contract)
//
// Notes:
//  * push() is unconditional (like ACL): applying id() to a node is a no-op by
//    contract, so Tag never needs an operator==.
//  * Example: range add / range sum
//      struct AddTag { long long add = 0;
//          static AddTag id() { return {}; }
//          static AddTag compose(const AddTag& f, const AddTag& g) { return {f.add + g.add}; } };
//      struct Sum { long long sum = 0;
//          static Sum e() { return {}; }
//          Sum operator+(const Sum& o) const { return {sum + o.sum}; }
//          static Sum map(const AddTag& f, const Sum& x, int l, int r) {
//              return {x.sum + f.add * (r - l + 1)}; } };
// ---------------------------------------------------------------------------
#include <cassert>
#include <vector>

template <class Info, class Tag>
class LazySegTreeInst {
    int n = 0;
    std::vector<Info> t;
    std::vector<Tag> lz;

    void pull(int i) { (IdxRec::rec(i), t[i]) = (IdxRec::rec(i << 1), t[i << 1]) + (IdxRec::rec(i << 1 | 1), t[i << 1 | 1]); }

    void apply_node(int i, int l, int r, const Tag& f) {
        (IdxRec::rec(i), t[i]) = Info::map(f, (IdxRec::rec(i), t[i]), l, r);
        (IdxRec::rec(i), lz[i]) = Tag::compose(f, (IdxRec::rec(i), lz[i]));
    }

    void push(int i, int l, int r) {
        if (l == r) return;
        int mid = (l + r) >> 1;
        apply_node(i << 1, l, mid, (IdxRec::rec(i), lz[i]));
        apply_node(i << 1 | 1, mid + 1, r, (IdxRec::rec(i), lz[i]));
        (IdxRec::rec(i), lz[i]) = Tag::id();
    }

    void build(int i, int l, int r, const std::vector<Info>& a) {
        if (l == r) { (IdxRec::rec(i), t[i]) = a[l]; return; }
        int mid = (l + r) >> 1;
        build(i << 1, l, mid, a);
        build(i << 1 | 1, mid + 1, r, a);
        pull(i);
    }

    // inclusive ql..qr, assumes overlap with [l, r]
    void update(int i, int l, int r, int ql, int qr, const Tag& f) {
        if (ql <= l && r <= qr) { apply_node(i, l, r, f); return; }
        push(i, l, r);
        int mid = (l + r) >> 1;
        if (ql <= mid) update(i << 1, l, mid, ql, qr, f);
        if (qr > mid) update(i << 1 | 1, mid + 1, r, ql, qr, f);
        pull(i);
    }

    void set_rec(int i, int l, int r, int p, const Info& x) {
        if (l == r) { (IdxRec::rec(i), t[i]) = x; return; }
        push(i, l, r);
        int mid = (l + r) >> 1;
        if (p <= mid) set_rec(i << 1, l, mid, p, x);
        else set_rec(i << 1 | 1, mid + 1, r, p, x);
        pull(i);
    }

    // inclusive ql..qr, assumes overlap with [l, r]
    Info query(int i, int l, int r, int ql, int qr) {
        if (ql <= l && r <= qr) return (IdxRec::rec(i), t[i]);
        push(i, l, r);
        int mid = (l + r) >> 1;
        if (qr <= mid) return query(i << 1, l, mid, ql, qr);
        if (ql > mid) return query(i << 1 | 1, mid + 1, r, ql, qr);
        return query(i << 1, l, mid, ql, qr) + query(i << 1 | 1, mid + 1, r, ql, qr);
    }

public:
    explicit LazySegTreeInst(int n_) : n(n_) {
        assert(n >= 1);
        t.assign(4 * n + 5, Info::e());
        lz.assign(4 * n + 5, Tag::id());
    }

    explicit LazySegTreeInst(const std::vector<Info>& a) : n((int)a.size()) {
        assert(n >= 1);
        t.assign(4 * n + 5, Info::e());
        lz.assign(4 * n + 5, Tag::id());
        build(1, 0, n - 1, a);
    }

    int size() const { return n; }
    Info all_prod() const { return (IdxRec::rec(1), t[1]); }

    void set(int p, const Info& x) {
        assert(0 <= p && p < n);
        set_rec(1, 0, n - 1, p, x);
    }

    Info get(int p) {
        assert(0 <= p && p < n);
        return prod(p, p + 1);
    }

    Info prod(int l, int r) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return Info::e();
        return query(1, 0, n - 1, l, r - 1);
    }

    void apply(int p, const Tag& f) {
        assert(0 <= p && p < n);
        update(1, 0, n - 1, p, p, f);
    }

    void apply(int l, int r, const Tag& f) {
        assert(0 <= l && l <= r && r <= n);
        if (l == r) return;
        update(1, 0, n - 1, l, r - 1, f);
    }

    // largest r in [l, n] with f(prod(l, r)) true
    template <class F>
    int max_right(int l, F f) {
        assert(0 <= l && l <= n);
        assert(f(Info::e()));
        if (l == n) return n;
        int res = n;
        bool found = false;
        Info acc = Info::e();
        auto dfs = [&](auto& dfs, int i, int nl, int nr) -> void {
            if (found || nr < l) return;
            if (l <= nl) {
                Info cand = acc + (IdxRec::rec(i), t[i]);
                if (f(cand)) { acc = cand; return; }
                if (nl == nr) { res = nl; found = true; return; }
                push(i, nl, nr);
                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1, nl, mid);
                if (found) return;
                dfs(dfs, i << 1 | 1, mid + 1, nr);
                return;
            }
            push(i, nl, nr);
            int mid = (nl + nr) >> 1;
            if (l <= mid) { dfs(dfs, i << 1, nl, mid); if (found) return; }
            dfs(dfs, i << 1 | 1, mid + 1, nr);
        };
        dfs(dfs, 1, 0, n - 1);
        return res;
    }

    // smallest l in [0, r] with f(prod(l, r)) true
    template <class F>
    int min_left(int r, F f) {
        assert(0 <= r && r <= n);
        assert(f(Info::e()));
        if (r == 0) return 0;
        int res = 0;
        bool found = false;
        Info acc = Info::e();
        const int R = r - 1;
        auto dfs = [&](auto& dfs, int i, int nl, int nr) -> void {
            if (found || nl > R) return;
            if (nr <= R) {
                Info cand = (IdxRec::rec(i), t[i]) + acc;
                if (f(cand)) { acc = cand; return; }
                if (nl == nr) { res = nl + 1; found = true; return; }
                push(i, nl, nr);
                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1 | 1, mid + 1, nr);
                if (found) return;
                dfs(dfs, i << 1, nl, mid);
                return;
            }
            push(i, nl, nr);
            int mid = (nl + nr) >> 1;
            if (R > mid) { dfs(dfs, i << 1 | 1, mid + 1, nr); if (found) return; }
            dfs(dfs, i << 1, nl, mid);
        };
        dfs(dfs, 1, 0, n - 1);
        return res;
    }
};
