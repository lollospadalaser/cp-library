// Edge-range test for seg.hpp / lazy_seg.hpp — every (l, r) pair, including empty ranges and
// endpoints outside the array, against brute force on a plain array.
// Build:  clang++ -std=c++17 -O2 -I .. stress_edges.cpp -o stress_edges
//         clang++ -std=c++17 -O2 -DSEG_FAST -DLAZY_FAST -I .. stress_edges.cpp -o stress_edges_fast
// Run:    ./stress_edges [scale]
#ifdef SEG_FAST
#include "seg_fast.hpp"
#include "lazy_seg_fast.hpp"
#else
#include "seg.hpp"
#include "lazy_seg.hpp"
#endif

#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(20261029ULL);

static const char *G_what = "";
static int G_n = -1, G_l = -1, G_r = -1;
static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s]: %s   (n=%d l=%d r=%d)\n", G_what, msg.c_str(), G_n, G_l, G_r);
    std::exit(1);
}
static void check(bool ok, const std::string &msg) { if (!ok) fail(msg); }

struct Sum {
    long long s = 0;
    static Sum e() { return {}; }
    Sum operator+(const Sum &o) const { return {s + o.s}; }
};
struct Add {
    long long a = 0;
    static Add id() { return {}; }
    static Add compose(const Add &f, const Add &g) { return {f.a + g.a}; }
};
struct SumL {
    long long s = 0;
    static SumL e() { return {}; }
    SumL operator+(const SumL &o) const { return {s + o.s}; }
    static SumL map(const Add &f, const SumL &x, int l, int r) { return {x.s + f.a * (r - l)}; }
};

static int clamp(int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v); }

static long long brute_sum(const std::vector<long long> &v, int l, int r) {
    int n = (int)v.size();
    l = clamp(l, 0, n), r = clamp(r, 0, n);
    long long s = 0;
    for (int i = l; i < r; i++) s += v[i];
    return s;
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    long long checked = 0;

    // scale repeats the whole exhaustive sweep with different array contents: the (l, r) grid is
    // already exhaustive, so more repetitions of the SAME values would prove nothing.
    for (int idx = 0; idx < 9 * scale; idx++) {
        int n = idx % 9 + 1, rep = idx / 9;
        std::vector<long long> v(n);
        std::vector<Sum> a(n);
        std::vector<SumL> b(n);
        // non-negative values keep range sums monotone, which max_right/min_left require
        for (int i = 0; i < n; i++) v[i] = rep == 0 ? i + 1 : (long long)(RNG() % 4), a[i].s = v[i], b[i].s = v[i];

        SegTree<Sum> st(a);
        LazySegTree<SumL, Add> lt(b);
        int lo = -n - 2, hi = 2 * n + 2;

        G_what = "prod", G_n = n;
        for (int l = lo; l <= hi; l++)
            for (int r = lo; r <= hi; r++) {
                G_l = l, G_r = r;
                long long want = brute_sum(v, l, r);
                check(st.prod(l, r).s == want, "seg prod");
                check(lt.prod(l, r).s == want, "lazy prod");
                checked += 2;
            }

        G_what = "apply";
        for (int l = lo; l <= hi; l++)
            for (int r = lo; r <= hi; r++) {
                G_l = l, G_r = r;
                std::vector<SumL> c(b);
                LazySegTree<SumL, Add> x(c);
                x.apply(l, r, {1});
                std::vector<long long> w(v);
                for (int i = clamp(l, 0, n); i < clamp(r, 0, n); i++) w[i]++;
                for (int i = 0; i < n; i++) check(x.get(i).s == w[i], "lazy apply result");
                check(x.prod(0, n).s == brute_sum(w, 0, n), "lazy apply total");
                checked += n + 1;
            }

        G_what = "max_right";
        for (int l = lo; l <= hi; l++) {
            G_l = l;
            for (long long T = 0; T <= 45; T += 3) {
                auto f = [&](Sum x) { return x.s <= T; };
                auto fl = [&](SumL x) { return x.s <= T; };
                int start = clamp(l, 0, n), want = start;
                while (want < n && brute_sum(v, start, want + 1) <= T) want++;
                check(st.max_right(l, f) == want, "seg max_right");
                check(lt.max_right(l, fl) == want, "lazy max_right");
                checked += 2;
            }
        }

        G_what = "min_left";
        for (int r = lo; r <= hi; r++) {
            G_r = r;
            for (long long T = 0; T <= 45; T += 3) {
                auto f = [&](Sum x) { return x.s <= T; };
                auto fl = [&](SumL x) { return x.s <= T; };
                int end = clamp(r, 0, n), want = end;
                while (want > 0 && brute_sum(v, want - 1, end) <= T) want--;
                check(st.min_left(r, f) == want, "seg min_left");
                check(lt.min_left(r, fl) == want, "lazy min_left");
                checked += 2;
            }
        }

        G_what = "valid";
        for (int l = 0; l <= n; l++)
            for (int r = l; r <= n; r++) {
                G_l = l, G_r = r;
                check(st.prod(l, r).s == brute_sum(v, l, r), "seg valid prod");
                check(lt.prod(l, r).s == brute_sum(v, l, r), "lazy valid prod");
                checked += 2;
            }
        if (rep == 0) std::printf("  n=%d: OK\n", n);
    }

    std::printf("stress_edges: ALL OK (%lld checks, scale %d)\n", checked, scale);
    return 0;
}
