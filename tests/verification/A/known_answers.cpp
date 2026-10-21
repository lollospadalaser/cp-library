// known_answers.cpp - hand-computed, human-checkable cases (no brute force):
// validates that the differential oracle semantics match the documented ones.
#include <algorithm>
#include <cstdio>
#include <vector>

#include "lazy_seg.hpp"
#include "seg.hpp"

static int fails = 0;
#define CHECK(cond, msg)                            \
    do {                                            \
        if (!(cond)) {                              \
            std::printf("FAIL: %s\n", msg);         \
            fails++;                                \
        } else {                                    \
            std::printf("ok  : %s\n", msg);         \
        }                                           \
    } while (0)

// ---- plain tree, max/min with negatives
struct MM {
    long long mn = (1LL << 62), mx = -(1LL << 62);
    static MM e() { return {}; }
    MM operator+(const MM& o) const {
        MM r;
        r.mn = std::min(mn, o.mn);
        r.mx = std::max(mx, o.mx);
        return r;
    }
};

// ---- lazy tree, range add / sum
struct AT {
    long long add = 0;
    static AT id() { return {}; }
    static AT compose(const AT& f, const AT& g) { return {f.add + g.add}; }
};
struct Sum {
    long long v = 0;
    static Sum e() { return {}; }
    Sum operator+(const Sum& o) const { return {v + o.v}; }
    static Sum map(const AT& f, const Sum& x, int l, int r) { return {x.v + f.add * (r - l + 1)}; }
};

// ---- lazy tree, range assign / sum
struct AS {
    bool has = false;
    long long v = 0;
    static AS id() { return {}; }
    static AS compose(const AS& f, const AS& g) { return f.has ? f : g; }
};
struct Sum2 {
    long long v = 0;
    static Sum2 e() { return {}; }
    Sum2 operator+(const Sum2& o) const { return {v + o.v}; }
    static Sum2 map(const AS& f, const Sum2& x, int l, int r) {
        if (!f.has) return x;
        return {f.v * (r - l + 1)};
    }
};

// ---- plain tree, xor
struct Xor {
    long long x = 0;
    static Xor e() { return {}; }
    Xor operator+(const Xor& o) const { return {x ^ o.x}; }
};

int main() {
    // ===== plain max/min: a = [3,-1,4,-1,5,-9,2,6]
    {
        std::vector<MM> a = {{3, 3}, {-1, -1}, {4, 4}, {-1, -1}, {5, 5}, {-9, -9}, {2, 2}, {6, 6}};
        SegTree<MM> t(a);
        MM p = t.prod(0, 8);
        CHECK(p.mn == -9 && p.mx == 6, "MM prod(0,8) = {min=-9,max=6}");
        p = t.prod(2, 5);
        CHECK(p.mn == -1 && p.mx == 5, "MM prod(2,5) = {min=-1,max=5}");
        t.set(5, {-100, -100});
        p = t.prod(4, 8);
        CHECK(p.mn == -100 && p.mx == 6, "MM after set(5,-100): prod(4,8) = {min=-100,max=6}");
        CHECK(t.get(5).mx == -100, "MM get(5).max = -100");
        CHECK(t.prod(5, 5).mn == (1LL << 62), "MM prod(5,5) == e()");
        int r = t.max_right(0, [](const MM& s) { return s.mx < 4; });
        CHECK(r == 2, "MM max_right(0, max<4) == 2  [prod(0,2).max=3 ok, prod(0,3).max=4]");
        int l = t.min_left(8, [](const MM& s) { return s.mn > -5; });
        CHECK(l == 6, "MM min_left(8, min>-5) == 6  [prod(6,8).min=2 ok, prod(5,8).min=-100]");
        CHECK(t.all_prod().mn == -100 && t.all_prod().mx == 6, "MM all_prod = {min=-100,max=6}");
    }

    // ===== lazy add/sum: a = [1..8]
    {
        std::vector<Sum> b;
        for (int i = 1; i <= 8; i++) b.push_back({i});
        LazySegTree<Sum, AT> t(b);
        t.apply(2, 5, AT{3});  // -> [1,2,6,7,8,6,7,8]
        CHECK(t.prod(1, 6).v == 29, "add: after apply(2,5,+3), prod(1,6) == 29");
        t.apply(0, 8, AT{1});  // -> [2,3,7,8,9,7,8,9]
        CHECK(t.prod(3, 4).v == 8, "add: after apply(0,8,+1), prod(3,4) == 8 (was 7, +1)");
        CHECK(t.prod(4, 5).v == 9, "add: after apply(0,8,+1), prod(4,5) == 9 (was 8, +1)");
        CHECK(t.all_prod().v == 53, "add: all_prod == 53");
        t.set(0, Sum{100});  // -> [100,3,7,8,9,7,8,9]
        CHECK(t.prod(0, 2).v == 103, "add: after set(0,100), prod(0,2) == 103");
        t.apply(0, 8, AT{-10});  // -> [90,-7,-3,-2,-1,-3,-2,-1]
        CHECK(t.prod(0, 8).v == 71, "add: after apply(0,8,-10), all_prod == 71");
        CHECK(t.get(1).v == -7, "add: get(1) == -7");
        int r = t.max_right(0, [](const Sum& s) { return s.v < 10; });
        CHECK(r == 0, "add: max_right(0, sum<10) == 0  [prod(0,1)=90 fails]");
        int l = t.min_left(8, [](const Sum& s) { return s.v < 50; });
        CHECK(l == 1, "add: min_left(8, sum<50) == 1  [prod(1,8)=-19 ok, prod(0,8)=71]");
    }

    // ===== lazy assign/sum with negatives: a = [-5,4,-3,2]
    {
        std::vector<Sum2> b = {{-5}, {4}, {-3}, {2}};
        LazySegTree<Sum2, AS> t(b);
        t.apply(1, 3, AS{true, 7});  // -> [-5,7,7,2]
        CHECK(t.prod(0, 4).v == 11, "assign: after assign(1,3,7), all_prod == 11");
        t.apply(0, 2, AS{true, -1});  // -> [-1,-1,7,2]
        CHECK(t.prod(0, 4).v == 7, "assign: after assign(0,2,-1), all_prod == 7");
        t.set(3, Sum2{-10});  // -> [-1,-1,7,-10]
        CHECK(t.prod(2, 4).v == -3, "assign: after set(3,-10), prod(2,4) == -3");
        CHECK(t.get(3).v == -10, "assign: get(3) == -10");
        CHECK(t.all_prod().v == -5, "assign: all_prod == -5");
        t.apply(0, 0, AS{true, 12345});  // empty range: no-op
        CHECK(t.all_prod().v == -5, "assign: empty apply is a no-op");
    }

    // ===== plain xor: a = [1,2,4,8]
    {
        std::vector<Xor> b = {{1}, {2}, {4}, {8}};
        SegTree<Xor> t(b);
        CHECK(t.prod(0, 4).x == 15, "xor: all_prod == 1^2^4^8 == 15");
        CHECK(t.prod(1, 3).x == 6, "xor: prod(1,3) == 2^4 == 6");
        t.set(2, {16});
        CHECK(t.all_prod().x == 27, "xor: after set(2,16), all == 27");
        CHECK(t.get(2).x == 16, "xor: get(2) == 16");
        CHECK(t.prod(0, 0).x == 0, "xor: prod(0,0) == e() == 0");
    }

    if (fails) {
        std::printf("KNOWN-ANSWER FAILURES: %d\n", fails);
        return 1;
    }
    std::printf("ALL KNOWN-ANSWER CHECKS PASS\n");
    return 0;
}
