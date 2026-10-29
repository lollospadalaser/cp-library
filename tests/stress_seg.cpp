// Stress test for seg.hpp — random ops vs a brute-force array.
// Build:  clang++ -std=c++17 -O2 -I .. stress_seg.cpp -o stress_seg
//         clang++ -std=c++17 -O2 -DSEG_FAST -I .. stress_seg.cpp -o stress_seg_fast   (the fast variant)
// Run:    ./stress_seg [scale]     (scale multiplies the iteration count)
#ifdef SEG_FAST
#include "seg_fast.hpp"
#else
#include "seg.hpp"
#endif

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <numeric>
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

// ------------------------------------------------------------- plain sum
struct SSum {
    long long sum = 0;
    static SSum e() { return {}; }
    SSum operator+(const SSum& o) const { return {sum + o.sum}; }
};

static void test_sum(int iters) {
    G_block = "plain sum + searches";
    using Tree = SegTree<SSum>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 19 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<SSum> a(n);
        for (auto& x : a) x.sum = rnd(0, 10);
        Tree t(a);
        std::vector<SSum> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 4);
            if (type == 0) {
                long long exp = 0;
                for (int i = l; i < r; ++i) exp += b[i].sum;
                check(t.prod(l, r).sum == exp, "prod");
            } else if (type == 1) {
                if (l == n) continue;
                SSum x{rnd(0, 10)};
                t.set(l, x); b[l] = x;
            } else if (type == 2) {
                if (l == n) continue;
                check(t.get(l).sum == b[l].sum, "get");
            } else if (type == 3) {
                long long X = rnd(1, (op % 2) ? 20LL * n + 5 : 12);
                auto f = [&](SSum x) { return x.sum < X; };
                check(t.max_right(l, f) == brute_max_right(b, l, f), "max_right");
            } else {
                long long X = rnd(1, (op % 2) ? 20LL * n + 5 : 12);
                auto f = [&](SSum x) { return x.sum < X; };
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

// ------------------------------------------------------------- plain min
struct SMin {
    long long mn = (long long)4e18;
    static SMin e() { return {(long long)4e18}; }
    SMin operator+(const SMin& o) const { return {std::min(mn, o.mn)}; }
};

static void test_min(int iters) {
    G_block = "plain min";
    using Tree = SegTree<SMin>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 19 == 0) n = (int)rnd(1, 300);
        G_n = n;
        std::vector<SMin> a(n);
        for (auto& x : a) x.mn = rnd(-10, 10);
        Tree t(a);
        std::vector<SMin> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 2);
            if (type == 0) {
                long long exp = (long long)4e18;
                for (int i = l; i < r; ++i) exp = std::min(exp, b[i].mn);
                check(t.prod(l, r).mn == exp, "prod");
            } else if (type == 1) {
                if (l == n) continue;
                SMin x{rnd(-10, 10)};
                t.set(l, x); b[l] = x;
            } else {
                if (l == n) continue;
                check(t.get(l).mn == b[l].mn, "get");
            }
        }
        for (int i = 0; i < n; ++i) check(t.get(i).mn == b[i].mn, "sweep get");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// ------------------------------------------------------------- plain gcd
struct SGcd {
    long long g = 0;
    static SGcd e() { return {}; }
    SGcd operator+(const SGcd& o) const { return {std::gcd(g, o.g)}; }
};

static void test_gcd(int iters) {
    G_block = "plain gcd + searches";
    using Tree = SegTree<SGcd>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 25);
        if (it % 19 == 0) n = (int)rnd(1, 200);
        G_n = n;
        std::vector<SGcd> a(n);
        for (auto& x : a) x.g = rnd(1, 1000);
        Tree t(a);
        std::vector<SGcd> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 4);
            if (type == 0) {
                long long exp = 0;
                for (int i = l; i < r; ++i) exp = std::gcd(exp, b[i].g);
                check(t.prod(l, r).g == exp, "prod");
            } else if (type == 1) {
                if (l == n) continue;
                SGcd x{rnd(1, 1000)};
                t.set(l, x); b[l] = x;
            } else if (type == 2) {
                if (l == n) continue;
                check(t.get(l).g == b[l].g, "get");
            } else if (type == 3) {
                // gcd only decreases as the range grows, so "g == 0 || g >= X" is
                // monotone (once false, stays false) and f(e()) = f(0) = true.
                long long X = rnd(1, (op % 2) ? 1000 : 20);
                auto f = [&](SGcd x) { return x.g == 0 || x.g >= X; };
                check(t.max_right(l, f) == brute_max_right(b, l, f), "max_right");
            } else {
                long long X = rnd(1, (op % 2) ? 1000 : 20);
                auto f = [&](SGcd x) { return x.g == 0 || x.g >= X; };
                check(t.min_left(r, f) == brute_min_left(b, r, f), "min_left");
            }
        }
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

// ------------------------------------------------------------- plain strings
struct SStr {
    std::string s;
    static SStr e() { return {std::string()}; }
    SStr operator+(const SStr& o) const { return {s + o.s}; }
};

static std::string rnd_str(int maxlen) {
    int L = (int)rnd(0, maxlen);
    std::string s;
    for (int i = 0; i < L; ++i) s.push_back((char)rnd('a', 'b'));
    return s;
}

static void test_str(int iters) {
    G_block = "plain strings (non-commutative) + searches";
    using Tree = SegTree<SStr>;
    for (int it = 0; it < iters; ++it) {
        G_it = it;
        int n = (int)rnd(1, 12);
        G_n = n;
        std::vector<SStr> a(n);
        for (auto& x : a) x.s = rnd_str(3);
        Tree t(a);
        std::vector<SStr> b = a;
        for (int op = 0; op < 50; ++op) {
            G_op = op;
            int l = (int)rnd(0, n), r = (int)rnd(0, n);
            if (l > r) std::swap(l, r);
            G_l = l; G_r = r;
            int type = (int)rnd(0, 4);
            if (type == 0) {
                std::string exp;
                for (int i = l; i < r; ++i) exp += b[i].s;
                check(t.prod(l, r).s == exp, "prod order");
            } else if (type == 1) {
                if (l == n) continue;
                SStr x{rnd_str(3)};
                t.set(l, x); b[l] = x;
            } else if (type == 2) {
                if (l == n) continue;
                check(t.get(l).s == b[l].s, "get");
            } else if (type == 3) {
                // "s <= T" is monotone under appending (once > T, always > T).
                std::string T = rnd_str(4);
                auto f = [&](SStr x) { return x.s <= T; };
                check(t.max_right(l, f) == brute_max_right(b, l, f), "max_right order");
            } else {
                // min_left grows the range on the LEFT, so use a predicate that is
                // monotone under prepending: rev(s) <= rev(T).
                std::string T = rnd_str(4);
                std::string revT(T.rbegin(), T.rend());
                auto f = [&](SStr x) {
                    std::string rs(x.s.rbegin(), x.s.rend());
                    return rs <= revT;
                };
                check(t.min_left(r, f) == brute_min_left(b, r, f), "min_left order");
            }
        }
        std::string all;
        for (int i = 0; i < n; ++i) { check(t.get(i).s == b[i].s, "sweep get"); all += b[i].s; }
        check(t.all_prod().s == all, "all_prod");
        check(t.prod(0, n).s == all, "prod full");
    }
    std::printf("  %s: OK (%d iters)\n", G_block, iters);
}

int main(int argc, char** argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    int base = 300;
    test_sum(base * scale);
    test_min(base * scale);
    test_gcd(base * scale);
    test_str(base * scale);
    #ifdef SEG_FAST
    std::printf("seg_fast.hpp: ALL OK\n");
#else
    std::printf("seg.hpp: ALL OK\n");
#endif
    return 0;
}
