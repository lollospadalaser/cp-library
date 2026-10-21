// exhaustive_seg.cpp — adversarial exhaustive tests for
//   /Users/lollo/Desktop/Programmi/C++/libraries/seg.hpp
// Build:
//   clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra \
//     -I /Users/lollo/Desktop/Programmi/C++/libraries exhaustive_seg.cpp -o exhaustive_seg
#include "seg.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <string>
#include <vector>

// ---------------------------------------------------------------- harness
static std::mt19937_64 RNG(0xC0FFEEull);
static long long CK_TOTAL = 0;

#define CK(cond, ...)                                                          \
    do {                                                                       \
        ++CK_TOTAL;                                                            \
        if (!(cond)) {                                                         \
            std::printf("\nFAIL(%s:%d) ", __FILE__, __LINE__);                 \
            std::printf(__VA_ARGS__);                                          \
            std::printf("\n");                                                 \
            std::fflush(stdout);                                               \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

static int G_n = -1, G_l = -1, G_r = -1, G_p = -1, G_mode = -1, G_trial = -1;
static long long G_X = 0;

static void print_array_sum(const std::vector<long long>& v) {
    std::printf("a = [");
    for (size_t i = 0; i < v.size(); ++i) std::printf("%s%lld", i ? "," : "", v[i]);
    std::printf("]\n");
}

// ------------------------------------------------------------ Info types
struct SSum {
    long long sum = 0;
    static SSum e() { return {}; }
    SSum operator+(const SSum& o) const { return {sum + o.sum}; }
    bool operator==(const SSum& o) const { return sum == o.sum; }
};

struct SMin {
    long long mn = (long long)4e18;
    static SMin e() { return {(long long)4e18}; }
    SMin operator+(const SMin& o) const { return {std::min(mn, o.mn)}; }
    bool operator==(const SMin& o) const { return mn == o.mn; }
};

struct SGcd {
    long long g = 0;
    static SGcd e() { return {}; }
    SGcd operator+(const SGcd& o) const { return {std::gcd(g, o.g)}; }
    bool operator==(const SGcd& o) const { return g == o.g; }
};

struct SStr {
    std::string s;
    static SStr e() { return {}; }
    SStr operator+(const SStr& o) const { return {s + o.s}; }
    bool operator==(const SStr& o) const { return s == o.s; }
};

// ------------------------------------------------------------ brute force
template <class T>
static T bprod(const std::vector<T>& b, int l, int r) {
    T acc = T::e();
    for (int i = l; i < r; ++i) acc = acc + b[i];
    return acc;
}
template <class T, class F>
static int bmax_right(const std::vector<T>& b, int l, F f) {
    T acc = T::e();
    for (int r = l; r < (int)b.size(); ++r) {
        if (!f(acc + b[r])) return r;
        acc = acc + b[r];
    }
    return (int)b.size();
}
template <class T, class F>
static int bmin_left(const std::vector<T>& b, int r, F f) {
    T acc = T::e();
    for (int l = r - 1; l >= 0; --l) {
        if (!f(b[l] + acc)) return l + 1;
        acc = b[l] + acc;
    }
    return 0;
}

// ---------------------------------------------------------------- sum family
static void test_sum_exhaustive() {
    static const char* tag = "sum";
    for (int n = 1; n <= 16; ++n) {
        G_n = n;
        for (int trial = 0; trial < 8; ++trial) {
            G_trial = trial;
            std::vector<SSum> a(n);
            std::vector<long long> raw(n);
            for (int i = 0; i < n; ++i) {
                long long v = (trial == 0)   ? 0
                              : (trial == 1) ? (i % 2)
                              : (trial == 2) ? ((i * 7 + 3) % 5)
                                             : (long long)(RNG() % 4);
                a[i] = {v};
                raw[i] = v;
            }
            SegTree<SSum> t(a);
            SegTree<SSum> t2(n);  // e()-filled, filled via set()
            for (int i = 0; i < n; ++i) t2.set(i, a[i]);
            CK(t.size() == n && t2.size() == n, "size (%s n=%d trial=%d)", tag, n, trial);

            // all (l, r) prod, get, all_prod
            for (int l = 0; l <= n; ++l)
                for (int r = l; r <= n; ++r) {
                    G_l = l; G_r = r;
                    long long exp = 0;
                    for (int i = l; i < r; ++i) exp += raw[i];
                    CK(t.prod(l, r).sum == exp, "prod(%d,%d)=%lld exp %lld (%s n=%d)",
                       l, r, t.prod(l, r).sum, exp, tag, n);
                    CK(t2.prod(l, r).sum == exp, "t2 prod(%d,%d) (%s n=%d)", l, r, tag, n);
                }
            for (int p = 0; p < n; ++p) {
                G_p = p;
                CK(t.get(p).sum == raw[p] && t2.get(p).sum == raw[p],
                   "get(%d) (%s n=%d)", p, tag, n);
            }
            long long tot = 0;
            for (long long v : raw) tot += v;
            CK(t.all_prod().sum == tot && t2.all_prod().sum == tot, "all_prod (%s n=%d)", tag, n);

            // point sets (boundaries included), then full grid searches
            std::vector<SSum> b = a;
            for (int p = 0; p < n; ++p) {
                SSum x{(long long)(RNG() % 8)};
                t.set(p, x);
                t2.set(p, x);
                b[p] = x;
                tot = 0;
                for (int i = 0; i < n; ++i) tot += b[i].sum;
                CK(t.get(p).sum == x.sum && t2.get(p).sum == x.sum, "after set get (%s n=%d)", tag, n);
                CK(t.all_prod().sum == tot, "after set all_prod (%s n=%d p=%d)", tag, n, p);
            }

            long long total = 0;
            for (int i = 0; i < n; ++i) total += b[i].sum;
            const long long Xmax = total + 1;
            for (int l = 0; l <= n; ++l) {
                G_l = l;
                for (long long X = 0; X <= Xmax; ++X) {
                    G_X = X;
                    for (int mode = 0; mode < 2; ++mode) {
                        G_mode = mode;
                        if (mode == 1 && X == 0) continue;  // f(e()) must hold
                        if (mode == 0) {
                            auto f = [X](SSum x) { return x.sum <= X; };
                            int got = t.max_right(l, f);
                            int exp = bmax_right(b, l, f);
                            CK(got == exp, "max_right l=%d X=%lld mode<= got %d exp %d (%s n=%d)",
                               l, X, got, exp, tag, n);
                            CK(f(bprod(b, l, got)), "max_right contract-f l=%d X=%lld", l, X);
                            CK(got == n || !f(bprod(b, l, got + 1)),
                               "max_right contract-next l=%d X=%lld", l, X);
                            int got2 = t2.max_right(l, f);
                            CK(got2 == exp, "t2 max_right l=%d X=%lld (%s n=%d)", l, X, tag, n);
                        } else {
                            auto f = [X](SSum x) { return x.sum < X; };
                            int got = t.max_right(l, f);
                            int exp = bmax_right(b, l, f);
                            CK(got == exp, "max_right l=%d X=%lld mode< got %d exp %d (%s n=%d)",
                               l, X, got, exp, tag, n);
                            int got2 = t2.max_right(l, f);
                            CK(got2 == exp, "t2 max_right l=%d X=%lld mode< (%s n=%d)", l, X, tag, n);
                        }
                    }
                }
            }
            for (int r = 0; r <= n; ++r) {
                G_r = r;
                for (long long X = 0; X <= Xmax; ++X) {
                    G_X = X;
                    for (int mode = 0; mode < 2; ++mode) {
                        G_mode = mode;
                        if (mode == 1 && X == 0) continue;
                        if (mode == 0) {
                            auto f = [X](SSum x) { return x.sum <= X; };
                            int got = t.min_left(r, f);
                            int exp = bmin_left(b, r, f);
                            CK(got == exp, "min_left r=%d X=%lld got %d exp %d (%s n=%d)",
                               r, X, got, exp, tag, n);
                            CK(f(bprod(b, got, r)), "min_left contract-f r=%d X=%lld", r, X);
                            CK(got == 0 || !f(bprod(b, got - 1, r)),
                               "min_left contract-prev r=%d X=%lld", r, X);
                            int got2 = t2.min_left(r, f);
                            CK(got2 == exp, "t2 min_left r=%d X=%lld (%s n=%d)", r, X, tag, n);
                        } else {
                            auto f = [X](SSum x) { return x.sum < X; };
                            int got = t.min_left(r, f);
                            int exp = bmin_left(b, r, f);
                            CK(got == exp, "min_left r=%d X=%lld mode< got %d exp %d (%s n=%d)",
                               r, X, got, exp, tag, n);
                            int got2 = t2.min_left(r, f);
                            CK(got2 == exp, "t2 min_left r=%d X=%lld mode< (%s n=%d)", r, X, tag, n);
                        }
                    }
                }
            }
            (void)print_array_sum;  // only used on failures in large-n fuzz
        }
    }
    std::printf("  [sum] exhaustive n=1..16 OK\n");
}

// ---------------------------------------------------------------- min family
static void test_min_exhaustive() {
    for (int n = 1; n <= 16; ++n) {
        G_n = n;
        for (int trial = 0; trial < 3; ++trial) {
            G_trial = trial;
            std::vector<SMin> a(n);
            std::vector<long long> raw(n);
            for (int i = 0; i < n; ++i) {
                long long v = (trial == 0) ? 7 : (trial == 1) ? (long long)((int)(RNG() % 7) - 3)
                                                              : (long long)((int)(RNG() % 2) - 1) * 5;
                a[i] = {v};
                raw[i] = v;
            }
            SegTree<SMin> t(a);
            std::vector<SMin> b = a;
            for (long long X = -4; X <= 8; ++X) {
                G_X = X;
                for (int l = 0; l <= n; ++l) {
                    G_l = l;
                    auto f = [X](SMin x) { return x.mn >= X; };
                    int got = t.max_right(l, f);
                    int exp = bmax_right(b, l, f);
                    CK(got == exp, "min max_right l=%d X=%lld got %d exp %d (n=%d)",
                       l, X, got, exp, n);
                }
                for (int r = 0; r <= n; ++r) {
                    G_r = r;
                    auto f = [X](SMin x) { return x.mn >= X; };
                    int got = t.min_left(r, f);
                    int exp = bmin_left(b, r, f);
                    CK(got == exp, "min min_left r=%d X=%lld got %d exp %d (n=%d)",
                       r, X, got, exp, n);
                }
            }
        }
    }
    std::printf("  [min] exhaustive n=1..16 OK\n");
}

// ---------------------------------------------------------------- gcd family
static void test_gcd_exhaustive() {
    for (int n = 1; n <= 16; ++n) {
        G_n = n;
        for (int trial = 0; trial < 3; ++trial) {
            G_trial = trial;
            std::vector<SGcd> a(n);
            std::vector<long long> raw(n);
            for (int i = 0; i < n; ++i) {
                long long v = (trial == 0) ? 12 : (long long)(1 + RNG() % 12);
                a[i] = {v};
                raw[i] = v;
            }
            SegTree<SGcd> t(a);
            std::vector<SGcd> b = a;
            for (long long X = 1; X <= 13; ++X) {
                G_X = X;
                for (int l = 0; l <= n; ++l) {
                    G_l = l;
                    auto f = [X](SGcd x) { return x.g == 0 || x.g >= X; };
                    int got = t.max_right(l, f);
                    int exp = bmax_right(b, l, f);
                    CK(got == exp, "gcd max_right l=%d X=%lld (n=%d)", l, X, n);
                }
                for (int r = 0; r <= n; ++r) {
                    G_r = r;
                    auto f = [X](SGcd x) { return x.g == 0 || x.g >= X; };
                    int got = t.min_left(r, f);
                    int exp = bmin_left(b, r, f);
                    CK(got == exp, "gcd min_left r=%d X=%lld (n=%d)", r, X, n);
                }
            }
        }
    }
    std::printf("  [gcd] exhaustive n=1..16 OK\n");
}

// ------------------------------------------------------------- string family
static int leading_run(const std::string& s) {
    int k = 0;
    while (k < (int)s.size() && s[k] == 'a') ++k;
    return k;
}
static int trailing_run(const std::string& s) {
    int k = 0;
    while (k < (int)s.size() && s[(int)s.size() - 1 - k] == 'a') ++k;
    return k;
}

static void test_str_exhaustive() {
    const std::vector<std::string> Ts = {"",  "a",  "b",   "aa",  "ab",
                                         "ba", "bb", "aab", "abb", "baa", "bbb"};
    for (int n = 1; n <= 16; ++n) {
        G_n = n;
        for (int trial = 0; trial < 3; ++trial) {
            G_trial = trial;
            std::vector<SStr> a(n);
            std::vector<std::string> raw(n);
            for (int i = 0; i < n; ++i) {
                std::string s(1, (trial == 0) ? 'a' : (trial == 1) ? 'b'
                                            : (RNG() % 2 ? 'a' : 'b'));
                if (trial == 2 && RNG() % 4 == 0) s = "";  // some empty elements too
                a[i] = {s};
                raw[i] = s;
            }
            SegTree<SStr> t(a);
            std::vector<SStr> b = a;
            for (int l = 0; l <= n; ++l) {
                G_l = l;
                for (int K = 0; K <= n + 1; ++K) {
                    G_X = K;
                    auto f = [K](SStr x) { return leading_run(x.s) <= K; };
                    int got = t.max_right(l, f);
                    int exp = bmax_right(b, l, f);
                    CK(got == exp, "str max_right l=%d K=%d got %d exp %d (n=%d)",
                       l, K, got, exp, n);
                }
                for (const auto& T : Ts) {
                    auto f = [&](SStr x) { return x.s <= T; };
                    int got = t.max_right(l, f);
                    int exp = bmax_right(b, l, f);
                    CK(got == exp, "str lex max_right l=%d T='%s' got %d exp %d (n=%d)",
                       l, T.c_str(), got, exp, n);
                }
            }
            for (int r = 0; r <= n; ++r) {
                G_r = r;
                for (int K = 0; K <= n + 1; ++K) {
                    G_X = K;
                    auto f = [K](SStr x) { return trailing_run(x.s) <= K; };
                    int got = t.min_left(r, f);
                    int exp = bmin_left(b, r, f);
                    CK(got == exp, "str min_left r=%d K=%d got %d exp %d (n=%d)",
                       r, K, got, exp, n);
                }
                for (const auto& T : Ts) {
                    std::string revT(T.rbegin(), T.rend());
                    auto f = [&](SStr x) {
                        std::string rs(x.s.rbegin(), x.s.rend());
                        return rs <= revT;
                    };
                    int got = t.min_left(r, f);
                    int exp = bmin_left(b, r, f);
                    CK(got == exp, "str revlex min_left r=%d T='%s' got %d exp %d (n=%d)",
                       r, T.c_str(), got, exp, n);
                }
            }
        }
    }
    std::printf("  [str] exhaustive n=1..16 OK\n");
}

// ------------------------------------------- random search grid, larger n
static void test_random_large_n() {
    const int Ns[] = {17, 19, 23, 24, 31, 32, 33, 47, 48, 63, 64, 65, 96, 100, 127, 128, 129,
                      200, 255, 256, 257, 300, 400, 511, 512, 513, 1000};
    for (int n : Ns) {
        G_n = n;
        std::vector<SSum> a(n);
        std::vector<long long> raw(n);
        for (int i = 0; i < n; ++i) {
            long long v = (long long)(RNG() % 5);
            a[i] = {v};
            raw[i] = v;
        }
        SegTree<SSum> t(a);
        std::vector<SSum> b = a;
        long long total = 0;
        for (long long v : raw) total += v;
        for (int s = 0; s < 1200; ++s) {
            int l = (int)(RNG() % (n + 1));
            long long X = (long long)(RNG() % (total + 2));
            if (RNG() % 3 == 0) X = (long long)(RNG() % 4);  // bias to tiny thresholds
            G_l = l;
            G_X = X;
            if (s % 2 == 0) {
                auto f = [X](SSum x) { return x.sum <= X; };
                int got = t.max_right(l, f);
                int exp = bmax_right(b, l, f);
                CK(got == exp, "large max_right n=%d l=%d X=%lld got %d exp %d", n, l, X, got, exp);
            } else {
                long long Xs = (X == 0 ? 1 : X);  // mode '<' needs f(e()) true: 0 < Xs
                auto f = [Xs](SSum x) { return x.sum < Xs; };
                int got = t.max_right(l, f);
                int exp = bmax_right(b, l, f);
                CK(got == exp, "large max_right< n=%d l=%d X=%lld got %d exp %d", n, l, Xs, got, exp);
            }
            int r = (int)(RNG() % (n + 1));
            G_r = r;
            if (s % 2 == 0) {
                auto f = [X](SSum x) { return x.sum <= X; };
                int got = t.min_left(r, f);
                int exp = bmin_left(b, r, f);
                CK(got == exp, "large min_left n=%d r=%d X=%lld got %d exp %d", n, r, X, got, exp);
            } else {
                long long Xs = (X == 0 ? 1 : X);  // mode '<' needs f(e()) true: 0 < Xs
                auto f = [Xs](SSum x) { return x.sum < Xs; };
                int got = t.min_left(r, f);
                int exp = bmin_left(b, r, f);
                CK(got == exp, "large min_left< n=%d r=%d X=%lld got %d exp %d", n, r, Xs, got, exp);
            }
        }
    }
    std::printf("  [large-n random search grid] OK\n");
}

// ------------------------------------------------------------- n=1 corner
static void test_n1_corner() {
    SegTree<SSum> t(std::vector<SSum>{SSum{5}});
    CK(t.size() == 1, "n1 size");
    CK(t.get(0).sum == 5, "n1 get");
    CK(t.prod(0, 1).sum == 5, "n1 prod(0,1)");
    CK(t.prod(0, 0).sum == 0 && t.prod(1, 1).sum == 0, "n1 empty prod");
    CK(t.all_prod().sum == 5, "n1 all_prod");
    // f(e()) must be true (documented precondition): use thresholds valid at e()={0}.
    auto fT = [](SSum x) { return x.sum <= 100; };   // true everywhere
    auto fF0 = [](SSum x) { return x.sum <= 0; };    // true at e(), false once a[0]=5 joins
    CK(t.max_right(0, fT) == 1, "n1 max_right all-true");
    CK(t.max_right(0, fF0) == 0, "n1 max_right first-elem-false");   // r == l possible
    CK(t.max_right(1, fT) == 1 && t.max_right(1, fF0) == 1, "n1 max_right l==n");
    CK(t.min_left(1, fT) == 0, "n1 min_left all-true");
    CK(t.min_left(1, fF0) == 1, "n1 min_left first-elem-false");
    CK(t.min_left(0, fT) == 0 && t.min_left(0, fF0) == 0, "n1 min_left r==0");
    t.set(0, {-1});
    CK(t.get(0).sum == -1 && t.all_prod().sum == -1, "n1 set");
    auto fNeg = [](SSum x) { return x.sum >= -1; };
    CK(t.max_right(0, fNeg) == 1, "n1 neg max_right");
    std::printf("  [n=1 corner] OK\n");
}

int main() {
    test_n1_corner();
    test_sum_exhaustive();
    test_min_exhaustive();
    test_gcd_exhaustive();
    test_str_exhaustive();
    test_random_large_n();
    std::printf("exhaustive_seg: ALL OK  (checks=%lld)\n", CK_TOTAL);
    return 0;
}
