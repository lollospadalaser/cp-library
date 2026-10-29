// Stress test for lazy_seg.hpp — random ops vs a brute-force array.
// Build:  clang++ -std=c++17 -O2 -I .. stress_lazy.cpp -o stress_lazy
//         clang++ -std=c++17 -O2 -DLAZY_FAST -I .. stress_lazy.cpp -o stress_lazy_fast
// Run:    ./stress_lazy [scale]     (scale multiplies the iteration count)
#ifdef LAZY_FAST
#include "lazy_seg_fast.hpp"
#else
#include "lazy_seg.hpp"
#endif

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(20261002ULL);
static long long rnd(long long a, long long b) {
    return a + (long long)(RNG() % (unsigned long long)(b - a + 1));
}

static const char* G_block = "";
static int G_it = -1, G_op = -1, G_n = -1, G_l = -1, G_r = -1;

static void fail(const char* msg) {
    std::fprintf(stderr, "FAIL [%s]: %s   (it=%d op=%d n=%d l=%d r=%d)\n",
                 G_block, msg, G_it, G_op, G_n, G_l, G_r);
    std::exit(1);
}
static void check(bool ok, const char* msg) { if (!ok) fail(msg); }

template <class Info, class F>
static int brute_max_right(const std::vector<Info>& b, int l, F f) {
    Info acc = Info::e();
    for (int r = l; r < (int)b.size(); ++r) {
        if (!f(acc + b[r])) return r;
        acc = acc + b[r];
    }
    return (int)b.size();
}
template <class Info, class F>
static int brute_min_left(const std::vector<Info>& b, int r, F f) {
    Info acc = Info::e();
    for (int l = r - 1; l >= 0; --l) {
        if (!f(b[l] + acc)) return l + 1;
        acc = b[l] + acc;
    }
    return 0;
}

// =========================================================== 1) add / sum
struct AddTag {
    long long add = 0;
    static AddTag id() { return {}; }
    static AddTag compose(const AddTag& f, const AddTag& g) { return {f.add + g.add}; }
};
struct Sum {
    long long sum = 0;
    static Sum e() { return {}; }
    Sum operator+(const Sum& o) const { return {sum + o.sum}; }
    static Sum map(const AddTag& f, const Sum& x, int l, int r) {
        return {x.sum + f.add * (r - l)};
    }
};

static void test_add_sum(int iters) {
    G_block = "lazy add+sum + searches";
    using Tree = LazySegTree<Sum, AddTag>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 17 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = rnd(0, 10);
        Tree t(a);
        std::vector<Sum> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 6);
            if (type == 0) {
                if (l == r) continue;
                long long v = rnd(0, 10);                 // non-negative: keeps "sum < X" monotone
                t.apply(l, r, AddTag{v});
                for (int i = l; i < r; ++i) b[i] = Sum::map(AddTag{v}, b[i], i, i + 1);
            } else if (type == 1) {
                if (l == n) continue;
                long long v = rnd(0, 10);
                t.apply(l, AddTag{v});
                b[l] = Sum::map(AddTag{v}, b[l], l, l + 1);
            } else if (type == 2) {
                long long exp = 0;
                for (int i = l; i < r; ++i) exp += b[i].sum;
                check(t.prod(l, r).sum == exp, "prod");
            } else if (type == 3) {
                if (l == n) continue;
                Sum x{rnd(0, 10)};
                t.set(l, x); b[l] = x;
            } else if (type == 4) {
                long long X = rnd(1, (op % 2) ? 20LL * n + 5 : 12);
                auto f = [&](Sum x) { return x.sum < X; };
                check(t.max_right(l, f) == brute_max_right(b, l, f), "max_right");
            } else {
                long long X = rnd(1, (op % 2) ? 20LL * n + 5 : 12);
                auto f = [&](Sum x) { return x.sum < X; };
                check(t.min_left(r, f) == brute_min_left(b, r, f), "min_left");
            }
        }
        long long tot = 0;
        for (int i = 0; i < n; ++i) { check(t.get(i).sum == b[i].sum, "sweep get"); tot += b[i].sum; }
        check(t.all_prod().sum == tot, "all_prod");
        check(t.prod(0, n).sum == tot, "prod full");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// =========================================================== 2) add / min
struct AddTag2 {
    long long add = 0;
    static AddTag2 id() { return {}; }
    static AddTag2 compose(const AddTag2& f, const AddTag2& g) { return {f.add + g.add}; }
};
struct Min2 {
    long long mn = (long long)4e18;
    static Min2 e() { return {(long long)4e18}; }
    Min2 operator+(const Min2& o) const { return {std::min(mn, o.mn)}; }
    static Min2 map(const AddTag2& f, const Min2& x, int, int) {
        return {x.mn + f.add};
    }
};

static void test_add_min(int iters) {
    G_block = "lazy add+min";
    using Tree = LazySegTree<Min2, AddTag2>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 17 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<Min2> a(n);
        for (auto& x : a) x.mn = rnd(-10, 10);
        Tree t(a);
        std::vector<Min2> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 3);
            if (type == 0) {
                if (l == r) continue;
                long long v = rnd(-5, 5);
                t.apply(l, r, AddTag2{v});
                for (int i = l; i < r; ++i) b[i] = Min2::map(AddTag2{v}, b[i], i, i + 1);
            } else if (type == 1) {
                long long exp = (long long)4e18;
                for (int i = l; i < r; ++i) exp = std::min(exp, b[i].mn);
                check(t.prod(l, r).mn == exp, "prod");
            } else {
                if (l == n) continue;
                Min2 x{rnd(-10, 10)};
                t.set(l, x); b[l] = x;
            }
        }
        for (int i = 0; i < n; ++i) check(t.get(i).mn == b[i].mn, "sweep get");
        long long exp = (long long)4e18;
        for (int i = 0; i < n; ++i) exp = std::min(exp, b[i].mn);
        check(t.all_prod().mn == exp, "all_prod");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// ============================================== 3) affine (mul, add) / sum
static constexpr long long MOD = 998244353;

struct AffTag {
    long long mul = 1, add = 0;
    static AffTag id() { return {}; }
    static AffTag compose(const AffTag& f, const AffTag& g) {
        // f∘g : g first, then f
        return {f.mul * g.mul % MOD, (f.mul * g.add + f.add) % MOD};
    }
};
struct Aff {
    long long v = 0;
    static Aff e() { return {}; }
    Aff operator+(const Aff& o) const { return {(v + o.v) % MOD}; }
    static Aff map(const AffTag& f, const Aff& x, int l, int r) {
        return {(f.mul * x.v + f.add * (r - l)) % MOD};
    }
};

static void test_affine(int iters) {
    G_block = "lazy affine+sum (non-commutative compose)";
    using Tree = LazySegTree<Aff, AffTag>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 17 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<Aff> a(n);
        for (auto& x : a) x.v = rnd(0, MOD - 1);
        Tree t(a);
        std::vector<Aff> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 3);
            if (type == 0) {
                if (l == r) continue;
                AffTag f{rnd(0, 3), rnd(0, 5)};
                t.apply(l, r, f);
                for (int i = l; i < r; ++i) b[i] = Aff::map(f, b[i], i, i + 1);
            } else if (type == 1) {
                long long exp = 0;
                for (int i = l; i < r; ++i) exp = (exp + b[i].v) % MOD;
                check(t.prod(l, r).v == exp, "prod");
            } else {
                if (l == n) continue;
                Aff x{rnd(0, MOD - 1)};
                t.set(l, x); b[l] = x;
            }
        }
        long long tot = 0;
        for (int i = 0; i < n; ++i) { check(t.get(i).v == b[i].v, "sweep get"); tot = (tot + b[i].v) % MOD; }
        check(t.all_prod().v == tot, "all_prod");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// ============================================ 4) set+add (non-commutative)
struct SATag {
    bool hasSet = false;
    long long setv = 0, add = 0;
    static SATag id() { return {}; }
    static SATag compose(const SATag& f, const SATag& g) {
        // f∘g : g first, then f
        if (f.hasSet) return {true, f.setv, f.add};
        return {g.hasSet, g.setv, g.add + f.add};
    }
};
struct SA {
    long long v = 0;
    static SA e() { return {}; }
    SA operator+(const SA& o) const { return {v + o.v}; }
    static SA map(const SATag& f, const SA& x, int l, int r) {
        long long len = r - l;
        long long base = f.hasSet ? f.setv * len : x.v;
        return {base + f.add * len};
    }
};

static void test_set_add(int iters) {
    G_block = "lazy set+add (non-commutative compose)";
    using Tree = LazySegTree<SA, SATag>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 17 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<SA> a(n);
        for (auto& x : a) x.v = rnd(0, 30);
        Tree t(a);
        std::vector<SA> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 4);
            if (type == 0) {
                if (l == r) continue;
                SATag f = (op % 2) ? SATag{true, rnd(0, 30), rnd(0, 7)} : SATag{false, 0, rnd(0, 7)};
                t.apply(l, r, f);
                for (int i = l; i < r; ++i) b[i] = SA::map(f, b[i], i, i + 1);
            } else if (type == 1) {
                long long exp = 0;
                for (int i = l; i < r; ++i) exp += b[i].v;
                check(t.prod(l, r).v == exp, "prod");
            } else if (type == 2) {
                if (l == n) continue;
                SA x{rnd(0, 30)};
                t.set(l, x); b[l] = x;
            } else {
                if (l == n) continue;
                check(t.get(l).v == b[l].v, "get");
            }
        }
        long long tot = 0;
        for (int i = 0; i < n; ++i) { check(t.get(i).v == b[i].v, "sweep get"); tot += b[i].v; }
        check(t.all_prod().v == tot, "all_prod");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// ====================== 5) lazy tree over non-commutative Info (order test)
struct UnitTag {
    static UnitTag id() { return {}; }
    static UnitTag compose(const UnitTag&, const UnitTag&) { return {}; }
};
struct Str {
    std::string s;
    static Str e() { return {std::string()}; }
    Str operator+(const Str& o) const { return {s + o.s}; }
    static Str map(const UnitTag&, const Str& x, int, int) { return x; }
};

static std::string rnd_str(int maxlen) {
    int L = (int)rnd(0, maxlen);
    std::string s;
    for (int i = 0; i < L; ++i) s.push_back((char)rnd('a', 'b'));
    return s;
}

static void test_str_lazy(int iters) {
    G_block = "lazy strings (order in prod + searches)";
    using Tree = LazySegTree<Str, UnitTag>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 12);
        G_n = n;
        std::vector<Str> a(n);
        for (auto& x : a) x.s = rnd_str(3);
        Tree t(a);
        std::vector<Str> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 5);
            if (type == 0) {
                if (l == r) continue;
                t.apply(l, r, UnitTag{});     // no-op tag: exercises pushes only
            } else if (type == 1) {
                std::string exp;
                for (int i = l; i < r; ++i) exp += b[i].s;
                check(t.prod(l, r).s == exp, "prod order");
            } else if (type == 2) {
                if (l == n) continue;
                Str x{rnd_str(3)};
                t.set(l, x); b[l] = x;
            } else if (type == 3) {
                if (l == n) continue;
                check(t.get(l).s == b[l].s, "get");
            } else if (type == 4) {
                std::string T = rnd_str(4);
                auto f = [&](Str x) { return x.s <= T; };
                check(t.max_right(l, f) == brute_max_right(b, l, f), "max_right order");
            } else {
                // min_left grows the range on the LEFT, so use a predicate that is
                // monotone under prepending: rev(s) <= rev(T).
                std::string T = rnd_str(4);
                std::string revT(T.rbegin(), T.rend());
                auto f = [&](Str x) {
                    std::string rs(x.s.rbegin(), x.s.rend());
                    return rs <= revT;
                };
                check(t.min_left(r, f) == brute_min_left(b, r, f), "min_left order");
            }
        }
        std::string all;
        for (int i = 0; i < n; ++i) { check(t.get(i).s == b[i].s, "sweep get"); all += b[i].s; }
        check(t.all_prod().s == all, "all_prod");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

int main(int argc, char** argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    int base = 300;
    test_add_sum(base * scale);
    test_add_min(base * scale);
    test_affine(base * scale);
    test_set_add(base * scale);
    test_str_lazy(base * scale);
    #ifdef LAZY_FAST
    std::printf("lazy_seg_fast.hpp: ALL OK\n");
#else
    std::printf("lazy_seg.hpp: ALL OK\n");
#endif
    return 0;
}
