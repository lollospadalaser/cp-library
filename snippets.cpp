// Contest snippets: ready-made info/tag pairs for the contest edition.
// Copy the pair closest to your problem and adjust names / map() / compose().
// (The pairs are independent; each is complete. They compile as-is.)
// Self-check: clang++ -std=c++17 -DSNIPPETS_SELFTEST snippets.cpp -o /tmp/s && /tmp/s
#include "seg.hpp"
#include "lazy_seg.hpp"
#include <algorithm>

// ---------- 1) range add / range sum ----------
struct add {
    long long a = 0;
    static add id() { return {}; }
    static add compose(const add& f, const add& g) { return {f.a + g.a}; }
};
struct sum {
    long long s = 0;
    static sum e() { return {}; }
    sum operator+(const sum& o) const { return {s + o.s}; }
    static sum map(const add& f, const sum& x, int l, int r) { return {x.s + f.a * (r - l)}; }
};

// ---------- 2) range add / range min ----------
struct mn {
    long long m = (long long)4e18;
    static mn e() { return {(long long)4e18}; }
    mn operator+(const mn& o) const { return {std::min(m, o.m)}; }
    static mn map(const add& f, const mn& x, int, int) { return {x.m + f.a}; }
};

// ---------- 3) range add / range max ----------
struct mx {
    long long m = (long long)-4e18;
    static mx e() { return {(long long)-4e18}; }
    mx operator+(const mx& o) const { return {std::max(m, o.m)}; }
    static mx map(const add& f, const mx& x, int, int) { return {x.m + f.a}; }
};

// ---------- 4) range affine (x -> m*x + a) / range sum mod p ----------
constexpr long long MD = 998244353;
struct aff {
    long long m = 1, a = 0;
    static aff id() { return {}; }
    static aff compose(const aff& f, const aff& g) { return {f.m * g.m % MD, (f.m * g.a + f.a) % MD}; }
};
struct affsum {
    long long s = 0;
    static affsum e() { return {}; }
    affsum operator+(const affsum& o) const { return {(s + o.s) % MD}; }
    static affsum map(const aff& f, const affsum& x, int l, int r) { return {(f.m * x.s + f.a * (r - l)) % MD}; }
};

// ---------- 5) range assign + range add / range sum (non-commutative tags) ----------
struct setadd {
    bool has = false; long long v = 0, a = 0;      // first "set to v" (if has), then "add a"
    static setadd id() { return {}; }
    static setadd compose(const setadd& f, const setadd& g) {   // f∘g: g first
        if (f.has) return {true, f.v, f.a};
        return {g.has, g.v, g.a + f.a};
    }
};
struct setsum {
    long long s = 0;
    static setsum e() { return {}; }
    setsum operator+(const setsum& o) const { return {s + o.s}; }
    static setsum map(const setadd& f, const setsum& x, int l, int r) {
        long long len = r - l;
        return {(f.has ? f.v * len : x.s) + f.a * len};
    }
};

// ---------- usage ----------
// std::vector<sum> a(n); ...; segtree<sum> seg(a);
// seg.prod(l, r).s;  seg.set(p, {v});  seg.max_right(l, [&](sum x) { return x.s < X; });
// lazyseg<sum, add> st(a);  st.apply(l, r, {c});  st.prod(l, r).s;

#ifdef SNIPPETS_SELFTEST
#include <cassert>
#include <cstdio>
int main() {
    // 1) add / sum
    std::vector<sum> a = {{1}, {2}, {3}, {4}, {5}};
    lazyseg<sum, add> t1(a);
    t1.apply(1, 4, {10});                                        // 1 12 13 14 5
    assert(t1.prod(0, 5).s == 45 && t1.prod(2, 3).s == 13);
    assert(t1.max_right(0, [](sum x) { return x.s < 20; }) == 2);
    // 2) add / mn
    std::vector<mn> b = {{5}, {4}, {3}, {2}, {1}};
    lazyseg<mn, add> t2(b);
    t2.apply(0, 3, {10});                                        // 15 14 13 2 1
    assert(t2.prod(0, 5).m == 1 && t2.prod(0, 3).m == 13);
    // 3) add / max
    std::vector<mx> c = {{5}, {4}, {3}, {2}, {1}};
    lazyseg<mx, add> t3(c);
    t3.apply(2, 5, {-10});                                       // 5 4 -7 -8 -9
    assert(t3.prod(0, 5).m == 5 && t3.prod(3, 5).m == -8);
    // 4) affine / sum
    std::vector<affsum> d = {{2}, {3}, {4}};
    lazyseg<affsum, aff> t4(d);
    t4.apply(0, 3, {2, 1});                                      // 5 7 9
    t4.apply(1, 2, {0, 100});                                    // 5 100 9
    assert(t4.prod(0, 3).s == 114);
    // 5) set + add / sum
    std::vector<setsum> e = {{1}, {2}, {3}};
    lazyseg<setsum, setadd> t5(e);
    t5.apply(0, 3, {false, 0, 10});                              // 11 12 13
    t5.apply(1, 2, {true, 7, 0});                                // 11 7 13
    assert(t5.prod(0, 3).s == 31);
    t5.apply(0, 2, {false, 0, 1});                               // 12 8 13
    assert(t5.prod(0, 3).s == 33);
    // plain tree sanity
    segtree<sum> p(a);
    assert(p.prod(1, 4).s == 9 && p.get(3).s == 4);
    std::printf("snippets selftest: ALL OK\n");
    return 0;
}
#endif
