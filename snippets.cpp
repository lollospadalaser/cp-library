// Contest snippets: ready-made Info/Tag pairs for the contest edition.
// Copy the pair closest to your problem and adjust names / map() / compose().
// (The pairs are independent; each is complete. They compile as-is.)
// Self-check: clang++ -std=c++17 -DSNIPPETS_SELFTEST snippets.cpp -o /tmp/s && /tmp/s
#include "seg.hpp"
#include "lazy_seg.hpp"
#include <algorithm>

// ---------- 1) range add / range sum ----------
struct AddTag {
    long long a = 0;
    static AddTag id() { return {}; }
    static AddTag compose(const AddTag& f, const AddTag& g) { return {f.a + g.a}; }
};
struct SumInfo {
    long long s = 0;
    static SumInfo e() { return {}; }
    SumInfo operator+(const SumInfo& o) const { return {s + o.s}; }
    static SumInfo map(const AddTag& f, const SumInfo& x, int l, int r) { return {x.s + f.a * (r - l)}; }
};

// ---------- 2) range add / range min ----------
struct MinInfo {
    long long m = (long long)4e18;
    static MinInfo e() { return {(long long)4e18}; }
    MinInfo operator+(const MinInfo& o) const { return {std::min(m, o.m)}; }
    static MinInfo map(const AddTag& f, const MinInfo& x, int, int) { return {x.m + f.a}; }
};

// ---------- 3) range add / range max ----------
struct MaxInfo {
    long long m = (long long)-4e18;
    static MaxInfo e() { return {(long long)-4e18}; }
    MaxInfo operator+(const MaxInfo& o) const { return {std::max(m, o.m)}; }
    static MaxInfo map(const AddTag& f, const MaxInfo& x, int, int) { return {x.m + f.a}; }
};

// ---------- 4) range affine (x -> m*x + a) / range sum mod p ----------
constexpr long long MD = 998244353;
struct AffTag {
    long long m = 1, a = 0;
    static AffTag id() { return {}; }
    static AffTag compose(const AffTag& f, const AffTag& g) { return {f.m * g.m % MD, (f.m * g.a + f.a) % MD}; }
};
struct AffInfo {
    long long s = 0;
    static AffInfo e() { return {}; }
    AffInfo operator+(const AffInfo& o) const { return {(s + o.s) % MD}; }
    static AffInfo map(const AffTag& f, const AffInfo& x, int l, int r) { return {(f.m * x.s + f.a * (r - l)) % MD}; }
};

// ---------- 5) range assign + range add / range sum (non-commutative tags) ----------
struct SetTag {
    bool has = false; long long v = 0, a = 0;      // first "set to v" (if has), then "add a"
    static SetTag id() { return {}; }
    static SetTag compose(const SetTag& f, const SetTag& g) {   // f∘g: g first
        if (f.has) return {true, f.v, f.a};
        return {g.has, g.v, g.a + f.a};
    }
};
struct SetInfo {
    long long s = 0;
    static SetInfo e() { return {}; }
    SetInfo operator+(const SetInfo& o) const { return {s + o.s}; }
    static SetInfo map(const SetTag& f, const SetInfo& x, int l, int r) {
        long long len = r - l;
        return {(f.has ? f.v * len : x.s) + f.a * len};
    }
};

// ---------- usage ----------
// std::vector<SumInfo> a(n); ...; SegTree<SumInfo> seg(a);
// seg.prod(l, r).s;  seg.set(p, {v});  seg.max_right(l, [&](SumInfo x) { return x.s < X; });
// LazySegTree<SumInfo, AddTag> st(a);  st.apply(l, r, {c});  st.prod(l, r).s;

#ifdef SNIPPETS_SELFTEST
#include <cassert>
#include <cstdio>
int main() {
    // 1) add / sum
    std::vector<SumInfo> a = {{1}, {2}, {3}, {4}, {5}};
    LazySegTree<SumInfo, AddTag> t1(a);
    t1.apply(1, 4, {10});                                        // 1 12 13 14 5
    assert(t1.prod(0, 5).s == 45 && t1.prod(2, 3).s == 13);
    assert(t1.max_right(0, [](SumInfo x) { return x.s < 20; }) == 2);
    // 2) add / min
    std::vector<MinInfo> b = {{5}, {4}, {3}, {2}, {1}};
    LazySegTree<MinInfo, AddTag> t2(b);
    t2.apply(0, 3, {10});                                        // 15 14 13 2 1
    assert(t2.prod(0, 5).m == 1 && t2.prod(0, 3).m == 13);
    // 3) add / max
    std::vector<MaxInfo> c = {{5}, {4}, {3}, {2}, {1}};
    LazySegTree<MaxInfo, AddTag> t3(c);
    t3.apply(2, 5, {-10});                                       // 5 4 -7 -8 -9
    assert(t3.prod(0, 5).m == 5 && t3.prod(3, 5).m == -8);
    // 4) affine / sum
    std::vector<AffInfo> d = {{2}, {3}, {4}};
    LazySegTree<AffInfo, AffTag> t4(d);
    t4.apply(0, 3, {2, 1});                                      // 5 7 9
    t4.apply(1, 2, {0, 100});                                    // 5 100 9
    assert(t4.prod(0, 3).s == 114);
    // 5) set + add / sum
    std::vector<SetInfo> e = {{1}, {2}, {3}};
    LazySegTree<SetInfo, SetTag> t5(e);
    t5.apply(0, 3, {false, 0, 10});                              // 11 12 13
    t5.apply(1, 2, {true, 7, 0});                                // 11 7 13
    assert(t5.prod(0, 3).s == 31);
    t5.apply(0, 2, {false, 0, 1});                               // 12 8 13
    assert(t5.prod(0, 3).s == 33);
    // plain tree sanity
    SegTree<SumInfo> p(a);
    assert(p.prod(1, 4).s == 9 && p.get(3).s == 4);
    std::printf("snippets selftest: ALL OK\n");
    return 0;
}
#endif
