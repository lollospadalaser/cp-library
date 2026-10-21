// fuzz_seg.cpp - adversarial differential fuzzer for libraries/seg.hpp (SegTree<Info>).
// Written from scratch; does NOT reuse libraries/tests/stress_seg.cpp.
// Three Info types not covered by the existing reference tests:
//   TXOR    : xor-sum + monotone "bad" flag (predicate: bad==0)
//   TMAXMIN : max/min over signed values (max_right: mx < C ; min_left: mn > C)
//   TTRI    : NON-COMMUTATIVE saturating upper-triangular 2x2 matrices
//             [[a,b],[0,1]]; predicate (0,1)-entry b < K, provably monotone
//             in BOTH directions (append: b -> a*b2+b1 >= b1 ; prepend likewise).
// Oracle: brute-force std::vector scans, completely independent of the tree.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "seg.hpp"

static std::uint64_t RS = 0;
static std::uint64_t rnd() {
    std::uint64_t z = (RS += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static long long rrange(long long lo, long long hi) {
    return lo + (long long)(rnd() % (std::uint64_t)(hi - lo + 1));
}

static int g_nmax = 48;
static const char* g_name = "";
static int g_seed = 0;

[[noreturn]] static void fail_num(const char* what, long long got, long long want, int n, int it) {
    std::printf("FAIL [%s] seed=%d n=%d it=%d %s: got=%lld want=%lld\n", g_name, g_seed, n, it, what, got, want);
    std::fflush(stdout);
    std::exit(1);
}
[[noreturn]] static void fail_msg(const char* what, int n, int it) {
    std::printf("FAIL [%s] seed=%d n=%d it=%d %s\n", g_name, g_seed, n, it, what);
    std::fflush(stdout);
    std::exit(1);
}

// ---------------------------------------------------------------- Info A: xor
struct XorInfo {
    std::uint64_t x = 0;
    int bad = 0;
    static XorInfo e() { return {}; }
    XorInfo operator+(const XorInfo& o) const {
        XorInfo r;
        r.x = x ^ o.x;
        r.bad = bad | o.bad;
        return r;
    }
    bool operator==(const XorInfo& o) const { return x == o.x && bad == o.bad; }
};

struct XorPol {
    using Info = XorInfo;
    static long long lim;
    static void init() { lim = rrange(0, 0x7FFFFFFFLL); }
    static Info randElem() {
        std::uint64_t v = rnd() & 0x7FFFFFFFULL;
        Info r;
        r.x = v;
        r.bad = (v > (std::uint64_t)lim) ? 1 : 0;
        return r;
    }
    static long long randParam(int) { return 0; }
    static bool predR(const Info& s, long long) { return s.bad == 0; }
    static bool predL(const Info& s, long long) { return s.bad == 0; }
};
long long XorPol::lim = 0;

// ------------------------------------------------------- Info B: max/min
struct MaxMin {
    long long mn = (1LL << 62), mx = -(1LL << 62);
    static MaxMin e() { return {}; }
    MaxMin operator+(const MaxMin& o) const {
        MaxMin r;
        r.mn = std::min(mn, o.mn);
        r.mx = std::max(mx, o.mx);
        return r;
    }
    bool operator==(const MaxMin& o) const { return mn == o.mn && mx == o.mx; }
};

struct MaxMinPol {
    using Info = MaxMin;
    static void init() {}
    static Info randElem() {
        long long v = rrange(-1000000000LL, 1000000000LL);
        MaxMin r;
        r.mn = r.mx = v;
        return r;
    }
    static long long randParam(int) { return rrange(-1000000005LL, 1000000005LL); }
    static bool predR(const Info& s, long long c) { return s.mx < c; }
    static bool predL(const Info& s, long long c) { return s.mn > c; }
};

// --------------------------- Info C: non-commutative saturating triangular
static const long long TCAP = 4000000000000000000LL;  // 4e18 < LLONG_MAX
static long long tsat_mul(long long x, long long y) {
    if (x == 0 || y == 0) return 0;
    if (x > TCAP / y) return TCAP;
    long long r = x * y;
    return r > TCAP ? TCAP : r;
}
static long long tsat_add(long long x, long long y) { return x > TCAP - y ? TCAP : x + y; }

struct TriInfo {
    long long a = 1, b = 0;  // matrix [[a,b],[0,1]]
    static TriInfo e() { return {}; }
    TriInfo operator+(const TriInfo& o) const {
        TriInfo r;
        r.a = tsat_mul(a, o.a);
        r.b = tsat_add(tsat_mul(a, o.b), b);
        return r;
    }
    bool operator==(const TriInfo& o) const { return a == o.a && b == o.b; }
};

struct TriPol {
    using Info = TriInfo;
    static void init() {}
    static Info randElem() {
        TriInfo r;
        r.a = rrange(1, 6);
        r.b = rrange(0, 6);
        return r;
    }
    static long long randParam(int) { return rrange(1, 200); }
    static bool predR(const Info& s, long long k) { return s.b < k; }
    static bool predL(const Info& s, long long k) { return s.b < k; }
};

// ---------------------------------------------------------------- engine
template <class Info>
static Info fold(const std::vector<Info>& b, int l, int r) {
    Info acc = Info::e();
    for (int i = l; i < r; i++) acc = acc + b[i];
    return acc;
}

template <class Pol>
static void run_plain(std::uint64_t seed, int iters, const char* name, int fixed_n) {
    using Info = typename Pol::Info;
    RS = seed * 1000003ULL + 0x5DEECE66DULL;
    g_name = name;
    g_seed = (int)seed;
    Pol::init();
    int n;
    if (fixed_n > 0) n = fixed_n;
    else {
        n = (int)rrange(1, g_nmax);
        if ((rnd() & 3) == 0) n = (int)rrange(1, 6);
    }
    const bool id_init = (rnd() & 3) == 0;
    std::vector<Info> b((size_t)n);
    for (int i = 0; i < n; i++) b[i] = id_init ? Info::e() : Pol::randElem();
    std::unique_ptr<SegTree<Info>> tp;
    if (id_init) tp.reset(new SegTree<Info>(n));
    else tp.reset(new SegTree<Info>(b));
    SegTree<Info>& t = *tp;
    if (t.size() != n) fail_num("size", t.size(), n, n, -1);

    long long c_set = 0, c_prod = 0, c_get = 0, c_mr = 0, c_ml = 0, c_all = 0;

    // initial full verification
    if (!(t.all_prod() == fold(b, 0, n))) fail_msg("initial all_prod", n, -1);
    if (!(t.prod(0, n) == fold(b, 0, n))) fail_msg("initial prod(0,n)", n, -1);
    for (int i = 0; i < n; i++)
        if (!(t.get(i) == b[i])) fail_msg("initial get", n, -1);

    for (int it = 0; it < iters; it++) {
        int op = (int)(rnd() % 100);
        if (op < 30) {
            int p = (int)rrange(0, n - 1);
            Info x = Pol::randElem();
            t.set(p, x);
            b[p] = x;
            c_set++;
        } else if (op < 55) {
            int l = (int)rrange(0, n), r = (int)rrange(l, n);
            Info g = t.prod(l, r), w = fold(b, l, r);
            if (!(g == w)) fail_msg("prod mismatch", n, it);
            c_prod++;
        } else if (op < 65) {
            int p = (int)rrange(0, n - 1);
            if (!(t.get(p) == b[p])) fail_msg("get mismatch", n, it);
            c_get++;
        } else if (op < 80) {
            int l = (int)rrange(0, n);
            long long par = Pol::randParam(n);
            Info acc = Info::e();
            int r = l;
            while (r < n && Pol::predR(acc + b[r], par)) { acc = acc + b[r]; r++; }
            auto f = [&](const Info& s) { return Pol::predR(s, par); };
            int got = t.max_right(l, f);
            if (got != r) fail_num("max_right result", got, r, n, it);
            if (!Pol::predR(t.prod(l, got), par)) fail_msg("max_right contract f(prod(l,ret))==false", n, it);
            if (got < n && Pol::predR(t.prod(l, got + 1), par)) fail_msg("max_right not maximal", n, it);
            c_mr++;
        } else if (op < 95) {
            int r = (int)rrange(0, n);
            long long par = Pol::randParam(n);
            Info acc = Info::e();
            int l2 = r;
            while (l2 > 0 && Pol::predL(b[l2 - 1] + acc, par)) { acc = b[l2 - 1] + acc; l2--; }
            auto f = [&](const Info& s) { return Pol::predL(s, par); };
            int got = t.min_left(r, f);
            if (got != l2) fail_num("min_left result", got, l2, n, it);
            if (!Pol::predL(t.prod(got, r), par)) fail_msg("min_left contract f(prod(ret,r))==false", n, it);
            if (got > 0 && Pol::predL(t.prod(got - 1, r), par)) fail_msg("min_left not minimal", n, it);
            c_ml++;
        } else {
            if (!(t.all_prod() == fold(b, 0, n))) fail_msg("all_prod mismatch", n, it);
            c_all++;
        }
        if ((it & 63) == 63) {
            for (int i = 0; i < n; i++)
                if (!(t.get(i) == b[i])) fail_msg("full sweep get mismatch", n, it);
            if (!(t.all_prod() == fold(b, 0, n))) fail_msg("full sweep all_prod mismatch", n, it);
        }
    }
    std::printf("PASS [%s] seed=%llu n=%d iters=%d set=%lld prod=%lld get=%lld maxR=%lld minL=%lld allP=%lld\n",
                name, (unsigned long long)seed, n, iters, c_set, c_prod, c_get, c_mr, c_ml, c_all);
}

int main(int argc, char** argv) {
    int mode = 0;  // 0 default, 1 big, 2 edge, 3 huge
    int seeds = 150;
    if (argc > 1) {
        if (!std::strcmp(argv[1], "big")) mode = 1;
        else if (!std::strcmp(argv[1], "edge")) mode = 2;
        else if (!std::strcmp(argv[1], "huge")) mode = 3;
        else seeds = std::atoi(argv[1]);
    }

    if (mode == 3) {
        g_nmax = 100000;
        for (int s = 1; s <= 5; s++) {
            run_plain<XorPol>((std::uint64_t)s, 40, "TXOR", -1);
            run_plain<MaxMinPol>((std::uint64_t)s, 40, "TMAXMIN", -1);
            run_plain<TriPol>((std::uint64_t)s, 40, "TTRI", -1);
        }
        std::printf("ALL PASS (huge mode)\n");
    } else if (mode == 1) {
        g_nmax = 2500;
        for (int s = 1; s <= 12; s++) {
            run_plain<XorPol>((std::uint64_t)s, 150, "TXOR", -1);
            run_plain<MaxMinPol>((std::uint64_t)s, 150, "TMAXMIN", -1);
            run_plain<TriPol>((std::uint64_t)s, 150, "TTRI", -1);
        }
        std::printf("ALL PASS (big mode)\n");
    } else if (mode == 2) {
        g_nmax = 48;
        static const int ns[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 15, 16, 17, 24, 31, 32, 33,
                                 48, 63, 64, 65, 96, 127, 128, 129, 255, 256, 257, 511, 512, 513,
                                 1000, 1023, 1024, 1025};
        long long k = 0;
        for (int n : ns) {
            k++;
            int iters = n <= 128 ? 2500 : 500;
            run_plain<XorPol>((std::uint64_t)(1000 + k), iters, "TXOR", n);
            run_plain<MaxMinPol>((std::uint64_t)(2000 + k), iters, "TMAXMIN", n);
            run_plain<TriPol>((std::uint64_t)(3000 + k), iters, "TTRI", n);
        }
        std::printf("ALL PASS (edge mode)\n");
    } else {
        g_nmax = 48;
        for (int s = 1; s <= seeds; s++) {
            run_plain<XorPol>((std::uint64_t)s, 1500, "TXOR", -1);
            run_plain<MaxMinPol>((std::uint64_t)s, 1500, "TMAXMIN", -1);
            run_plain<TriPol>((std::uint64_t)s, 1500, "TTRI", -1);
        }
        std::printf("ALL PASS (%d seeds)\n", seeds);
    }
    return 0;
}
