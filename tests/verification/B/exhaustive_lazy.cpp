// exhaustive_lazy.cpp — adversarial tests for
//   /Users/lollo/Desktop/Programmi/C++/libraries/lazy_seg.hpp
// Every element is re-read via get(i) after EVERY operation, plus all_prod and
// spot prod() checks against a brute-force mirror.
// Build:
//   clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra \
//     -I /Users/lollo/Desktop/Programmi/C++/libraries exhaustive_lazy.cpp -o exhaustive_lazy
#include "lazy_seg.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(0xBADC0DEull);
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

// ------------------------------------------------------------ Info / Tag types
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
        return {x.sum + f.add * (r - l + 1)};
    }
    bool operator==(const Sum& o) const { return sum == o.sum; }
};

struct AddTag2 {
    long long add = 0;
    static AddTag2 id() { return {}; }
    static AddTag2 compose(const AddTag2& f, const AddTag2& g) { return {f.add + g.add}; }
};
struct Min2 {
    long long mn = (long long)4e18;
    static Min2 e() { return {(long long)4e18}; }
    Min2 operator+(const Min2& o) const { return {std::min(mn, o.mn)}; }
    static Min2 map(const AddTag2& f, const Min2& x, int, int) { return {x.mn + f.add}; }
    bool operator==(const Min2& o) const { return mn == o.mn; }
};

static constexpr long long MOD = 998244353;
struct AffTag {
    long long mul = 1, add = 0;
    static AffTag id() { return {}; }
    static AffTag compose(const AffTag& f, const AffTag& g) {  // f after g
        return {f.mul * g.mul % MOD, (f.mul * g.add + f.add) % MOD};
    }
};
struct Aff {
    long long v = 0;
    static Aff e() { return {}; }
    Aff operator+(const Aff& o) const { return {(v + o.v) % MOD}; }
    static Aff map(const AffTag& f, const Aff& x, int l, int r) {
        return {(f.mul * x.v + f.add * (r - l + 1)) % MOD};
    }
    bool operator==(const Aff& o) const { return v == o.v; }
};

struct UnitTag {
    static UnitTag id() { return {}; }
    static UnitTag compose(const UnitTag&, const UnitTag&) { return {}; }
};
struct Str {
    std::string s;
    static Str e() { return {}; }
    Str operator+(const Str& o) const { return {s + o.s}; }
    static Str map(const UnitTag&, const Str& x, int, int) { return x; }
    bool operator==(const Str& o) const { return s == o.s; }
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

// ------------------------------------------------------------- full verify
template <class Tree, class T>
static void verify_full(Tree& t, const std::vector<T>& b, const char* kind, int it, int op) {
    const int n = (int)b.size();
    CK(t.size() == n, "%s it=%d op=%d size", kind, it, op);
    for (int i = 0; i < n; ++i)
        CK(t.get(i) == b[i], "%s it=%d op=%d: get(%d) mismatch", kind, it, op, i);
    T tot = bprod(b, 0, n);
    CK(t.all_prod() == tot, "%s it=%d op=%d: all_prod mismatch", kind, it, op);
    CK(t.prod(0, n) == tot, "%s it=%d op=%d: prod(0,n) mismatch", kind, it, op);
    for (int s = 0; s < 2; ++s) {
        int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
        if (l > r) std::swap(l, r);
        CK(t.prod(l, r) == bprod(b, l, r), "%s it=%d op=%d: prod(%d,%d) mismatch",
           kind, it, op, l, r);
    }
    CK(t.prod(n, n) == T::e(), "%s it=%d op=%d: prod(n,n) mismatch", kind, it, op);
}

// --------------------------------------------- contract checks for test types
static void contract_checks() {
    // map(id, x) == x  and  map(f, map(g, x)) == map(compose(f, g), x)  and
    // homomorphism, for every pair of Info/Tag used below.
    for (int it = 0; it < 300; ++it) {
        int l1 = (int)(RNG() % 20), l2 = l1 + (int)(RNG() % 20), l3 = l2 + (int)(RNG() % 20);
        int l = (int)(RNG() % 10), r = l + (int)(RNG() % 10);

        {
            Sum x{(long long)(RNG() % 100)};
            AddTag f{(long long)(RNG() % 10)}, g{(long long)(RNG() % 10)};
            CK(Sum::map(AddTag::id(), x, l, r) == x, "contract add id");
            CK(Sum::map(f, Sum::map(g, x, l, r), l, r) ==
                   Sum::map(AddTag::compose(f, g), x, l, r), "contract add compose");
            Sum y{(long long)(RNG() % 100)};
            CK(Sum::map(f, x + y, l1, l3) ==
                   Sum::map(f, x, l1, l2) + Sum::map(f, y, l2 + 1, l3), "contract add hom");
        }
        {
            Min2 x{(long long)(RNG() % 100) - 50};
            AddTag2 f{(long long)(RNG() % 10) - 5}, g{(long long)(RNG() % 10) - 5};
            CK(Min2::map(AddTag2::id(), x, l, r) == x, "contract min id");
            CK(Min2::map(f, Min2::map(g, x, l, r), l, r) ==
                   Min2::map(AddTag2::compose(f, g), x, l, r), "contract min compose");
        }
        {
            Aff x{(long long)(RNG() % MOD)};
            AffTag f{(long long)(RNG() % 4), (long long)(RNG() % 6)};
            AffTag g{(long long)(RNG() % 4), (long long)(RNG() % 6)};
            CK(Aff::map(AffTag::id(), x, l, r) == x, "contract aff id");
            CK(Aff::map(f, Aff::map(g, x, l, r), l, r) ==
                   Aff::map(AffTag::compose(f, g), x, l, r), "contract aff compose");
            Aff y{(long long)(RNG() % MOD)};
            CK(Aff::map(f, x + y, l1, l3) ==
                   Aff::map(f, x, l1, l2) + Aff::map(f, y, l2 + 1, l3), "contract aff hom");
        }
        {
            Str x{std::string(1, (char)('a' + RNG() % 2))};
            CK(Str::map(UnitTag::id(), x, l, r) == x, "contract str id");
        }
    }
    std::printf("  [five-function contract for test algebras] OK\n");
}

// boundary-heavy threshold picker over [0, total+1]; f(e())-valid for "<=X".
static long long pick_threshold(long long total) {
    switch (RNG() % 6) {
        case 0: return 0;
        case 1: return 1;
        case 2: return total;
        case 3: return total + 1;
        default: return (long long)(RNG() % (total + 2));
    }
}

// --------------------------------------------------- kind 0: add / sum
static void mixed_add_sum(int n, int iters, int ops) {
    using Tree = LazySegTree<Sum, AddTag>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 6);
        Tree t(a);
        std::vector<Sum> b = a;
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            int p = (int)(RNG() % n);
            switch (RNG() % 7) {
                case 0:
                case 1: {
                    if (l == r) break;
                    long long v = (long long)(RNG() % 6);
                    t.apply(l, r, AddTag{v});
                    for (int i = l; i < r; ++i) b[i] = Sum::map(AddTag{v}, b[i], i, i);
                    break;
                }
                case 2: {
                    long long v = (long long)(RNG() % 6);
                    t.apply(p, AddTag{v});
                    b[p] = Sum::map(AddTag{v}, b[p], p, p);
                    break;
                }
                case 3: {
                    Sum x{(long long)(RNG() % 10)};  // non-negative: keeps sum-predicates monotone
                    t.set(p, x);
                    b[p] = x;
                    break;
                }
                case 4: {
                    long long total = 0;
                    for (auto& x : b) total += x.sum;
                    long long X = pick_threshold(total);
                    auto f = [X](Sum x) { return x.sum <= X; };
                    CK(t.max_right(l, f) == bmax_right(b, l, f),
                       "addsum it=%d op=%d max_right l=%d X=%lld", it, op, l, X);
                    break;
                }
                case 5: {
                    long long total = 0;
                    for (auto& x : b) total += x.sum;
                    long long X = pick_threshold(total);
                    if (X == 0) X = 1;
                    auto f = [X](Sum x) { return x.sum < X; };
                    CK(t.min_left(r, f) == bmin_left(b, r, f),
                       "addsum it=%d op=%d min_left r=%d X=%lld", it, op, r, X);
                    break;
                }
                default: {
                    long long total = 0;
                    for (auto& x : b) total += x.sum;
                    long long X = pick_threshold(total);
                    auto f = [X](Sum x) { return x.sum <= X; };
                    CK(t.min_left(r, f) == bmin_left(b, r, f),
                       "addsum it=%d op=%d min_left r=%d X=%lld", it, op, r, X);
                    if (X == 0) X = 1;
                    auto g = [X](Sum x) { return x.sum < X; };
                    CK(t.max_right(l, g) == bmax_right(b, l, g),
                       "addsum it=%d op=%d max_right< l=%d X=%lld", it, op, l, X);
                    break;
                }
            }
            verify_full(t, b, "addsum", it, op);
        }
        // note: sums may be negative now; only f(e())-valid <= / < predicates were used
    }
    std::printf("  [add/sum mixed, n=%d] OK\n", n);
}

// ----------------------------------- kind 1: add / min with negatives
static void mixed_add_min_neg(int n, int iters, int ops) {
    using Tree = LazySegTree<Min2, AddTag2>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Min2> a(n);
        for (auto& x : a) x.mn = (long long)((int)(RNG() % 11) - 5);
        Tree t(a);
        std::vector<Min2> b = a;
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            int p = (int)(RNG() % n);
            switch (RNG() % 6) {
                case 0:
                case 1: {
                    if (l == r) break;
                    long long v = (long long)((int)(RNG() % 7) - 3);
                    t.apply(l, r, AddTag2{v});
                    for (int i = l; i < r; ++i) b[i] = Min2::map(AddTag2{v}, b[i], i, i);
                    break;
                }
                case 2: {
                    long long v = (long long)((int)(RNG() % 7) - 3);
                    t.apply(p, AddTag2{v});
                    b[p] = Min2::map(AddTag2{v}, b[p], p, p);
                    break;
                }
                case 3: {
                    Min2 x{(long long)((int)(RNG() % 11) - 5)};
                    t.set(p, x);
                    b[p] = x;
                    break;
                }
                default: {
                    long long lo = b[0].mn, hi = b[0].mn;
                    for (auto& x : b) { lo = std::min(lo, x.mn); hi = std::max(hi, x.mn); }
                    long long X;
                    switch (RNG() % 6) {
                        case 0: X = lo - 1; break;
                        case 1: X = lo; break;
                        case 2: X = hi; break;
                        case 3: X = hi + 1; break;
                        default: X = lo - 2 + (long long)(RNG() % (unsigned long long)(hi - lo + 5)); break;
                    }
                    auto f = [X](Min2 x) { return x.mn >= X; };
                    if (RNG() % 2) {
                        CK(t.max_right(l, f) == bmax_right(b, l, f),
                           "addmin it=%d op=%d max_right l=%d X=%lld", it, op, l, X);
                    } else {
                        CK(t.min_left(r, f) == bmin_left(b, r, f),
                           "addmin it=%d op=%d min_left r=%d X=%lld", it, op, r, X);
                    }
                    break;
                }
            }
            verify_full(t, b, "addmin", it, op);
        }
    }
    std::printf("  [add/min negative-value mixed, n=%d] OK\n", n);
}

// ------------------------------------- kind 2: affine (non-commutative compose)
static void mixed_affine(int n, int iters, int ops) {
    using Tree = LazySegTree<Aff, AffTag>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Aff> a(n);
        for (auto& x : a) x.v = (long long)(RNG() % MOD);
        Tree t(a);
        std::vector<Aff> b = a;
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            int p = (int)(RNG() % n);
            switch (RNG() % 5) {
                case 0:
                case 1:
                case 2: {
                    if (l == r) break;
                    AffTag f{(long long)(RNG() % 4), (long long)(RNG() % 6)};
                    t.apply(l, r, f);
                    for (int i = l; i < r; ++i) b[i] = Aff::map(f, b[i], i, i);
                    break;
                }
                case 3: {
                    AffTag f{(long long)(RNG() % 4), (long long)(RNG() % 6)};
                    t.apply(p, f);
                    b[p] = Aff::map(f, b[p], p, p);
                    break;
                }
                default: {
                    Aff x{(long long)(RNG() % MOD)};
                    t.set(p, x);
                    b[p] = x;
                    break;
                }
            }
            verify_full(t, b, "affine", it, op);
        }
    }
    std::printf("  [affine mixed (push/compose order), n=%d] OK\n", n);
}

// ------------------------------------------- kind 3: strings + no-op tag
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
static std::string rnd_str012(int maxlen) {
    int len = (int)(RNG() % (maxlen + 1));
    std::string s;
    for (int i = 0; i < len; ++i) s.push_back((char)(RNG() % 2 ? 'a' : 'b'));
    return s;
}

static void mixed_str(int n, int iters, int ops) {
    using Tree = LazySegTree<Str, UnitTag>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Str> a(n);
        for (auto& x : a) x.s = rnd_str012(1);
        Tree t(a);
        std::vector<Str> b = a;
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            int p = (int)(RNG() % n);
            switch (RNG() % 6) {
                case 0:
                case 1: {
                    if (l == r) break;
                    t.apply(l, r, UnitTag{});  // pushes both ways, value unchanged
                    break;
                }
                case 2: {
                    Str x{rnd_str012(2)};
                    t.set(p, x);
                    b[p] = x;
                    break;
                }
                case 3: {
                    int K = (int)(RNG() % (n + 2));
                    if (RNG() % 3 == 0) K = (int)(RNG() % 3);
                    auto f = [K](Str x) { return leading_run(x.s) <= K; };
                    CK(t.max_right(l, f) == bmax_right(b, l, f),
                       "str it=%d op=%d max_right l=%d K=%d", it, op, l, K);
                    break;
                }
                case 4: {
                    int K = (int)(RNG() % (n + 2));
                    if (RNG() % 3 == 0) K = (int)(RNG() % 3);
                    auto f = [K](Str x) { return trailing_run(x.s) <= K; };
                    CK(t.min_left(r, f) == bmin_left(b, r, f),
                       "str it=%d op=%d min_left r=%d K=%d", it, op, r, K);
                    break;
                }
                default: {
                    std::string T = rnd_str012(3);
                    if (RNG() % 2) {
                        auto f = [&](Str x) { return x.s <= T; };
                        CK(t.max_right(l, f) == bmax_right(b, l, f),
                           "str it=%d op=%d lex max_right l=%d T='%s'", it, op, l, T.c_str());
                    } else {
                        std::string revT(T.rbegin(), T.rend());
                        auto f = [&](Str x) {
                            std::string rs(x.s.rbegin(), x.s.rend());
                            return rs <= revT;
                        };
                        CK(t.min_left(r, f) == bmin_left(b, r, f),
                           "str it=%d op=%d revlex min_left r=%d T='%s'", it, op, r, T.c_str());
                    }
                    break;
                }
            }
            verify_full(t, b, "str", it, op);
        }
    }
    std::printf("  [strings + no-op tag mixed, n=%d] OK\n", n);
}

// ------------------- kind 4: tag-accumulation bursts (compose-order sensitive)
// Consecutive apply() calls with NO reads in between let two non-commutative
// tags pile up on the same node; only then does the f-vs-g order inside
// lz[i] = compose(?, lz[i]) become observable. One full verify per burst.
static void burst_affine(int n, int iters) {
    using Tree = LazySegTree<Aff, AffTag>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Aff> a(n);
        for (auto& x : a) x.v = (long long)(RNG() % MOD);
        Tree t(a);
        std::vector<Aff> b = a;
        int ops = 2 + (int)(RNG() % 6);
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            if (l == r && n >= 1) l = 0, r = n;  // mostly non-empty
            AffTag f{(long long)(RNG() % 4), (long long)(RNG() % 6)};
            if (RNG() % 6 == 0 && n >= 1) {
                int p = (int)(RNG() % n);
                t.apply(p, f);
                b[p] = Aff::map(f, b[p], p, p);
            } else {
                t.apply(l, r, f);
                for (int i = l; i < r; ++i) b[i] = Aff::map(f, b[i], i, i);
            }
        }
        verify_full(t, b, "burst-affine", it, 0);
    }
    // deterministic minimal cases of the same shape
    {
        std::vector<Aff> a(5);
        for (auto& x : a) x.v = (long long)(RNG() % MOD);
        Tree t(a);
        std::vector<Aff> b = a;
        AffTag f{2, 3}, g{3, 5};
        t.apply(0, 5, f);
        t.apply(0, 5, g);  // two tags on the root without a push
        for (int i = 0; i < 5; ++i) b[i] = Aff::map(g, Aff::map(f, b[i], i, i), i, i);
        verify_full(t, b, "burst-det", 0, 0);
        t.apply(1, 4, AffTag{3, 1});
        t.apply(0, 5, AffTag{0, 7});
        for (int i = 1; i < 4; ++i) b[i] = Aff::map(AffTag{3, 1}, b[i], i, i);   // only 1..3
        for (int i = 0; i < 5; ++i) b[i] = Aff::map(AffTag{0, 7}, b[i], i, i);   // then all
        verify_full(t, b, "burst-det2", 0, 1);
    }
    std::printf("  [affine tag-accumulation bursts n=%d] OK\n", n);
}

// same burst idea for add/sum: tags pile up on nodes, then one full verify
static void burst_add_sum(int n, int iters) {
    using Tree = LazySegTree<Sum, AddTag>;
    for (int it = 0; it < iters; ++it) {
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 6);
        Tree t(a);
        std::vector<Sum> b = a;
        int ops = 2 + (int)(RNG() % 6);
        for (int op = 0; op < ops; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            if (l == r && n >= 1) l = 0, r = n;
            long long v = (long long)((int)(RNG() % 13) - 6);  // negative tags too
            t.apply(l, r, AddTag{v});
            for (int i = l; i < r; ++i) b[i] = Sum::map(AddTag{v}, b[i], i, i);
        }
        // check all_prod BEFORE any pushes happen (t[1] must already reflect tags)
        CK(t.all_prod() == bprod(b, 0, n), "burst-addsum all_prod it=%d", it);
        verify_full(t, b, "burst-addsum", it, 0);
    }
    std::printf("  [add/sum tag-accumulation bursts n=%d] OK\n", n);
}

// ------------------- systematic all-(l,r) apply + (l,X) search grid, lazy tree
static void all_ranges_lazy() {
    using Tree = LazySegTree<Sum, AddTag>;
    for (int n = 1; n <= 16; ++n) {
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 4);
        Tree t(a);
        std::vector<Sum> b = a;
        for (int l = 0; l <= n; ++l) {
            for (int r = l; r <= n; ++r) {
                long long v = (long long)(1 + RNG() % 3);
                t.apply(l, r, AddTag{v});
                for (int i = l; i < r; ++i) b[i] = Sum::map(AddTag{v}, b[i], i, i);
                verify_full(t, b, "allranges", n, l * 100 + r);
            }
        }
        // now every element was tagged multiple times; grid-search against brute
        long long total = 0;
        for (auto& x : b) total += x.sum;
        for (int l = 0; l <= n; ++l) {
            for (long long X = 0; X <= total + 1; ++X) {
                auto f = [X](Sum x) { return x.sum <= X; };
                CK(t.max_right(l, f) == bmax_right(b, l, f),
                   "allranges max_right n=%d l=%d X=%lld", n, l, X);
                CK(t.all_prod() == bprod(b, 0, n), "allranges all_prod after search n=%d", n);
                if (X >= 1) {
                    auto g = [X](Sum x) { return x.sum < X; };
                    CK(t.min_left(l, g) == bmin_left(b, l, g),
                       "allranges min_left n=%d r=%d X=%lld", n, l, X);
                }
            }
        }
        verify_full(t, b, "allranges-final", n, 0);
    }
    std::printf("  [systematic all-(l,r) apply + (l,X) search grid, lazy n=1..16] OK\n");
}

// ---------------------------------------------- directed push/apply storms
static void directed_seqs() {
    for (int n = 1; n <= 16; ++n) {
        using Tree = LazySegTree<Sum, AddTag>;
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 4);
        Tree t(a);
        std::vector<Sum> b = a;
        // left-to-right growing applies: only the left spine sees updates
        for (int k = 0; k < n; ++k) {
            t.apply(0, k + 1, AddTag{1});
            for (int i = 0; i <= k; ++i) b[i] = Sum::map(AddTag{1}, b[i], i, i);
            verify_full(t, b, "directed-ltr", n, k);
        }
        // right-to-left shrinking applies: right spine
        for (int k = n; k >= 1; --k) {
            t.apply(k - 1, n, AddTag{2});
            for (int i = k - 1; i < n; ++i) b[i] = Sum::map(AddTag{2}, b[i], i, i);
            verify_full(t, b, "directed-rtl", n, k);
        }
        // full-range apply, then explode it with point sets, then full-range again
        t.apply(0, n, AddTag{5});
        for (int i = 0; i < n; ++i) b[i] = Sum::map(AddTag{5}, b[i], i, i);
        verify_full(t, b, "directed-full", n, 0);
        for (int i = 0; i < n; ++i) {
            Sum x{(long long)i};
            t.set(i, x);
            b[i] = x;
            verify_full(t, b, "directed-sets", n, i);
        }
        t.apply(0, n, AddTag{7});
        for (int i = 0; i < n; ++i) b[i] = Sum::map(AddTag{7}, b[i], i, i);
        verify_full(t, b, "directed-full2", n, 1);
        // alternating half-open applies that never cover a whole node boundary
        for (int i = 0; i < n; ++i) {
            t.apply(i, i + 1, AddTag{-3});  // negative at the leaf level
            b[i] = Sum::map(AddTag{-3}, b[i], i, i);
        }
        verify_full(t, b, "directed-point", n, 2);
        CK(t.all_prod() == bprod(b, 0, n), "directed all_prod");
    }
    std::printf("  [directed apply/set storms n=1..16] OK\n");
}

// --------------------------------------------------------------- n=1 corner
static void n1_corner() {
    using Tree = LazySegTree<Sum, AddTag>;
    {
        Tree t(std::vector<Sum>{Sum{5}});
        CK(t.size() == 1 && t.get(0).sum == 5 && t.prod(0, 1).sum == 5, "n1 basic");
        CK(t.prod(0, 0).sum == 0 && t.prod(1, 1).sum == 0, "n1 empty ranges");
        t.apply(0, 1, AddTag{2});
        CK(t.get(0).sum == 7, "n1 apply range");
        t.apply(0, AddTag{3});
        CK(t.get(0).sum == 10, "n1 apply point");
        t.apply(0, 0, AddTag{100});  // empty range: no-op
        CK(t.get(0).sum == 10, "n1 apply empty");
        t.set(0, {1});
        auto f5 = [](Sum x) { return x.sum <= 5; };
        auto f0 = [](Sum x) { return x.sum <= 0; };
        CK(t.get(0).sum == 1, "n1 set");
        CK(t.max_right(0, f5) == 1 && t.max_right(0, f0) == 0, "n1 max_right");
        CK(t.max_right(1, f5) == 1, "n1 max_right l==n");
        CK(t.min_left(1, f5) == 0 && t.min_left(1, f0) == 1, "n1 min_left");
        CK(t.min_left(0, f5) == 0, "n1 min_left r==0");
        t.apply(0, 1, AddTag{4});
        CK(t.get(0).sum == 5 && t.all_prod().sum == 5, "n1 all_prod after pushes");
    }
    {  // e()-filled constructor
        Tree t(1);
        CK(t.get(0).sum == 0, "n1 e-filled");
        t.apply(0, AddTag{7});
        CK(t.get(0).sum == 7 && t.all_prod().sum == 7, "n1 e-filled apply");
        t.set(0, {9});
        CK(t.get(0).sum == 9, "n1 e-filled set");
    }
    std::printf("  [lazy n=1 corner] OK\n");
}

// ------------------------------------------------------------- large-n fuzz
static void fuzz_large() {
    using Tree = LazySegTree<Sum, AddTag>;
    const int Ns[] = {17, 23, 31, 33, 64, 65, 100, 128, 129, 200, 257, 300};
    for (int n : Ns) {
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 4);
        Tree t(a);
        std::vector<Sum> b = a;
        for (int op = 0; op < 3000; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            int p = (int)(RNG() % n);
            int type = (int)(RNG() % 6);
            if (type <= 1) {
                if (l == r) continue;
                long long v = (long long)(RNG() % 3);
                t.apply(l, r, AddTag{v});
                for (int i = l; i < r; ++i) b[i] = Sum::map(AddTag{v}, b[i], i, i);
            } else if (type == 2) {
                Sum x{(long long)p};
                t.set(p, x);
                b[p] = x;
            } else if (type == 3) {
                long long total = 0;
                for (auto& x : b) total += x.sum;
                long long X = pick_threshold(total);
                auto f = [X](Sum x) { return x.sum <= X; };
                if (RNG() % 2)
                    CK(t.max_right(l, f) == bmax_right(b, l, f),
                       "fuzz max_right n=%d l=%d X=%lld", n, l, X);
                else
                    CK(t.min_left(r, f) == bmin_left(b, r, f),
                       "fuzz min_left n=%d r=%d X=%lld", n, r, X);
            } else {
                CK(t.get(p) == b[p], "fuzz get n=%d p=%d", n, p);
                CK(t.prod(l, r) == bprod(b, l, r), "fuzz prod n=%d l=%d r=%d", n, l, r);
            }
            if (op % 15 == 0 || n <= 33) {
                for (int i = 0; i < n; ++i)
                    CK(t.get(i) == b[i], "fuzz sweep n=%d op=%d i=%d", n, op, i);
                CK(t.all_prod() == bprod(b, 0, n), "fuzz all_prod n=%d op=%d", n, op);
            }
        }
    }
    std::printf("  [large-n lazy fuzz n up to 300] OK\n");
}

int main() {
    contract_checks();
    n1_corner();
    all_ranges_lazy();
    directed_seqs();
    for (int n = 1; n <= 16; ++n) {
        int iters = (n <= 4) ? 400 : 250;
        mixed_add_sum(n, iters, 30);
        mixed_add_min_neg(n, iters, 30);
        mixed_affine(n, iters, 30);
        mixed_str(n, iters, 30);
        burst_affine(n, iters * 2);
        burst_add_sum(n, iters * 2);
    }
    fuzz_large();
    std::printf("exhaustive_lazy: ALL OK  (checks=%lld)\n", CK_TOTAL);
    return 0;
}
