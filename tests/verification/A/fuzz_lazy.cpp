// fuzz_lazy.cpp - adversarial differential fuzzer for libraries/lazy_seg.hpp
// (LazySegTree<Info,Tag>). Written from scratch; does NOT reuse
// libraries/tests/stress_lazy.cpp.
// Four (Info,Tag) pairs, all with a brute-force oracle that applies tags to
// single elements via Info::map(f, x, i, i) (valid by the map homomorphism):
//   LSUMADD    : range add + (sum,mn,mx) with NEGATIVE values
//                max_right pred: mx < C ; min_left pred: mn > C  (provably monotone)
//   LSUMASSIGN : range assign + (sum,mn,mx), negatives, same predicates
//   LSUMNN     : range add, NONNEGATIVE values, pred: sum < C  (both directions)
//   LMATCONJ   : 2x2 matrices mod 998244353 under matrix MULTIPLICATION
//                (NON-COMMUTATIVE), tag = conjugation X -> P X P^-1 with
//                P=[[a,b],[0,1]], a!=0; searches use the provably monotone
//                count predicate cnt < K, and every search is followed by
//                full-state cross-checks so corrupted lazy tags are caught.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "lazy_seg.hpp"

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
static int g_trace_seed = -1;  // env FUZZ_TRACE_SEED: print every op of that seed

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

static const long long P = 998244353;

static long long mpow(long long b, long long e, long long m) {
    long long r = 1 % m;
    b %= m;
    while (e > 0) {
        if (e & 1) r = r * b % m;
        b = b * b % m;
        e >>= 1;
    }
    return r;
}

// ---------------------------------------------------------------- tags
struct AddTag {
    long long add = 0;
    static AddTag id() { return {}; }
    static AddTag compose(const AddTag& f, const AddTag& g) { return {f.add + g.add}; }
};

struct AssignTag {
    bool has = false;
    long long v = 0;
    static AssignTag id() { return {}; }
    static AssignTag compose(const AssignTag& f, const AssignTag& g) { return f.has ? f : g; }
};

// conjugation tag P=[[a,b],[0,1]], a != 0 mod P
struct CTag {
    long long a = 1, b = 0;
    static CTag id() { return {}; }
    static CTag compose(const CTag& f, const CTag& g) {
        CTag r;
        r.a = f.a * g.a % P;
        r.b = (f.a * g.b + f.b) % P;
        return r;
    }
};

// ---------------------------------------------------------------- Info 1
// cnt = number of NON-EMPTY elements in the segment. combine dispatches on cnt
// so that e() is an EXACT neutral element (contract requirement) even though
// mn/mx carry infinite sentinels. map() is the element-wise action extended to
// a node of cnt real elements (len is implied by cnt, not by r-l+1).
struct SumAgg {
    long long sum = 0;
    int cnt = 0;
    long long mn = (1LL << 62), mx = -(1LL << 62);
    static SumAgg e() { return {}; }

    static SumAgg map(const AddTag& f, const SumAgg& x, int l, int r) {
        (void)l;
        (void)r;
        if (x.cnt == 0) return x;
        SumAgg y;
        y.cnt = x.cnt;
        y.sum = x.sum + f.add * x.cnt;
        y.mn = x.mn + f.add;
        y.mx = x.mx + f.add;
        return y;
    }
    static SumAgg map(const AssignTag& f, const SumAgg& x, int l, int r) {
        (void)l;
        (void)r;
        if (!f.has || x.cnt == 0) return x;
        SumAgg y;
        y.cnt = x.cnt;
        y.sum = f.v * x.cnt;
        y.mn = y.mx = f.v;
        return y;
    }

    SumAgg operator+(const SumAgg& o) const {
        if (cnt == 0) return o;
        if (o.cnt == 0) return *this;
        SumAgg r;
        r.cnt = cnt + o.cnt;
        r.sum = sum + o.sum;
        r.mn = std::min(mn, o.mn);
        r.mx = std::max(mx, o.mx);
        return r;
    }
    bool operator==(const SumAgg& o) const { return sum == o.sum && cnt == o.cnt && mn == o.mn && mx == o.mx; }
};

// ---------------------------------------------------------------- Info 2
struct Mat {
    long long a = 1, b = 0, c = 0, d = 1;  // identity by default
};

struct MatInfo {
    Mat m;
    int cnt = 0;
    static MatInfo e() { return {}; }
    static MatInfo map(const CTag& f, const MatInfo& x, int l, int r) {
        (void)l;
        (void)r;
        // P X P^{-1}, P = [[a,b],[0,1]], P^{-1} = [[ai,-b*ai],[0,1]]
        long long ai = mpow(f.a, P - 2, P);
        long long q12 = (P - (f.b * ai) % P) % P;
        long long r11 = (f.a * x.m.a + f.b * x.m.c) % P;
        long long r12 = (f.a * x.m.b + f.b * x.m.d) % P;
        long long r21 = x.m.c % P;
        long long r22 = x.m.d % P;
        MatInfo y;
        y.cnt = x.cnt;
        y.m.a = (r11 * ai + r12 * 0) % P;
        y.m.b = (r11 * q12 + r12) % P;
        y.m.c = (r21 * ai + r22 * 0) % P;
        y.m.d = (r21 * q12 + r22) % P;
        return y;
    }
    MatInfo operator+(const MatInfo& o) const {
        MatInfo r;
        r.cnt = cnt + o.cnt;
        r.m.a = (m.a * o.m.a + m.b * o.m.c) % P;
        r.m.b = (m.a * o.m.b + m.b * o.m.d) % P;
        r.m.c = (m.c * o.m.a + m.d * o.m.c) % P;
        r.m.d = (m.c * o.m.b + m.d * o.m.d) % P;
        return r;
    }
    bool operator==(const MatInfo& o) const {
        return cnt == o.cnt && m.a == o.m.a && m.b == o.m.b && m.c == o.m.c && m.d == o.m.d;
    }
};

// ---------------------------------------------------------------- policies
struct LSumAddPol {
    using Info = SumAgg;
    using Tag = AddTag;
    static void init() {}
    static Info randElem() {
        long long v = rrange(-1000, 1000);
        SumAgg r;
        r.sum = r.mn = r.mx = v;
        r.cnt = 1;
        return r;
    }
    static Tag randTag() {
        if ((rnd() % 8) == 0) return Tag::id();
        Tag t;
        t.add = rrange(-50, 50);
        return t;
    }
    static long long randParam(int) { return rrange(-2600, 2600); }
    static bool predR(const Info& s, long long c) { return s.mx < c; }
    static bool predL(const Info& s, long long c) { return s.mn > c; }
};

struct LSumAssignPol {
    using Info = SumAgg;
    using Tag = AssignTag;
    static void init() {}
    static Info randElem() {
        long long v = rrange(-1000, 1000);
        SumAgg r;
        r.sum = r.mn = r.mx = v;
        r.cnt = 1;
        return r;
    }
    static Tag randTag() {
        if ((rnd() % 8) == 0) return Tag::id();
        Tag t;
        t.has = true;
        t.v = rrange(-1000, 1000);
        return t;
    }
    static long long randParam(int) { return rrange(-2600, 2600); }
    static bool predR(const Info& s, long long c) { return s.mx < c; }
    static bool predL(const Info& s, long long c) { return s.mn > c; }
};

struct LSumNNPol {
    using Info = SumAgg;
    using Tag = AddTag;
    static void init() {}
    static Info randElem() {
        long long v = rrange(0, 1000);
        SumAgg r;
        r.sum = r.mn = r.mx = v;
        r.cnt = 1;
        return r;
    }
    static Tag randTag() {
        if ((rnd() % 8) == 0) return Tag::id();
        Tag t;
        t.add = rrange(0, 20);
        return t;
    }
    static long long randParam(int n) { return rrange(1, 1000LL * n + 10); }
    static bool predR(const Info& s, long long c) { return s.sum < c; }
    static bool predL(const Info& s, long long c) { return s.sum < c; }
};

struct LMatPol {
    using Info = MatInfo;
    using Tag = CTag;
    static void init() {}
    static Info randElem() {
        MatInfo r;
        r.cnt = 1;
        r.m.a = rrange(0, P - 1);
        r.m.b = rrange(0, P - 1);
        r.m.c = rrange(0, P - 1);
        r.m.d = rrange(0, P - 1);
        return r;
    }
    static Tag randTag() {
        if ((rnd() % 8) == 0) return CTag::id();
        CTag t;
        t.a = rrange(1, P - 1);
        t.b = rrange(0, P - 1);
        return t;
    }
    static long long randParam(int n) { return rrange(1, n + 8); }
    static bool predR(const Info& s, long long k) { return s.cnt < k; }
    static bool predL(const Info& s, long long k) { return s.cnt < k; }
};

// ---------------------------------------------------------------- trace printers
static void prinfo(const SumAgg& s) { std::printf("(sum=%lld,mn=%lld,mx=%lld)", s.sum, s.mn, s.mx); }
static void prinfo(const MatInfo& s) { std::printf("(cnt=%d,[%lld,%lld,%lld,%lld])", s.cnt, s.m.a, s.m.b, s.m.c, s.m.d); }
static void prtag(const AddTag& f) { std::printf("(add=%lld)", f.add); }
static void prtag(const AssignTag& f) { std::printf("(has=%d,v=%lld)", (int)f.has, f.v); }
static void prtag(const CTag& f) { std::printf("(a=%lld,b=%lld)", f.a, f.b); }

// ---------------------------------------------------------------- engine
template <class Info>
static Info fold(const std::vector<Info>& b, int l, int r) {
    Info acc = Info::e();
    for (int i = l; i < r; i++) acc = acc + b[i];
    return acc;
}

template <class Pol>
static void run_lazy(std::uint64_t seed, int iters, const char* name, int fixed_n) {
    using Info = typename Pol::Info;
    using Tag = typename Pol::Tag;
    RS = seed * 1000003ULL + 0xC0FFEEULL;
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
    const bool trace = ((int)seed == g_trace_seed);
    std::vector<Info> b((size_t)n);
    for (int i = 0; i < n; i++) b[i] = id_init ? Info::e() : Pol::randElem();
    if (trace) {
        std::printf("TRACE [%s] seed=%llu n=%d iters=%d id_init=%d\n", name, (unsigned long long)seed, n, iters, (int)id_init);
        for (int i = 0; i < n; i++) std::printf("  b[%d] = ", i), prinfo(b[i]), std::printf("\n");
    }
    std::unique_ptr<LazySegTree<Info, Tag>> tp;
    if (id_init) tp.reset(new LazySegTree<Info, Tag>(n));
    else tp.reset(new LazySegTree<Info, Tag>(b));
    LazySegTree<Info, Tag>& t = *tp;
    if (t.size() != n) fail_num("size", t.size(), n, n, -1);

    long long c_ar = 0, c_ap = 0, c_set = 0, c_prod = 0, c_get = 0, c_mr = 0, c_ml = 0, c_all = 0;

    if (!(t.all_prod() == fold(b, 0, n))) fail_msg("initial all_prod", n, -1);
    if (!(t.prod(0, n) == fold(b, 0, n))) fail_msg("initial prod(0,n)", n, -1);
    for (int i = 0; i < n; i++)
        if (!(t.get(i) == b[i])) fail_msg("initial get", n, -1);

    for (int it = 0; it < iters; it++) {
        int op = (int)(rnd() % 100);
        if (op < 18) {
            int l = (int)rrange(0, n), r = (int)rrange(l, n);
            if ((rnd() % 10) == 0) r = l;  // empty range must be a no-op
            Tag f = Pol::randTag();
            if (trace) { std::printf("it=%d op=%d applyR l=%d r=%d tag=", it, op, l, r); prtag(f); std::printf("\n"); }
            t.apply(l, r, f);
            for (int i = l; i < r; i++) b[i] = Info::map(f, b[i], i, i);
            c_ar++;
        } else if (op < 30) {
            int p = (int)rrange(0, n - 1);
            Tag f = Pol::randTag();
            if (trace) { std::printf("it=%d op=%d applyP p=%d tag=", it, op, p); prtag(f); std::printf("\n"); }
            t.apply(p, f);
            b[p] = Info::map(f, b[p], p, p);
            c_ap++;
        } else if (op < 38) {
            int p = (int)rrange(0, n - 1);
            Info x = Pol::randElem();
            if (trace) { std::printf("it=%d op=%d set p=%d x=", it, op, p); prinfo(x); std::printf("\n"); }
            t.set(p, x);
            b[p] = x;
            c_set++;
        } else if (op < 58) {
            int l = (int)rrange(0, n), r = (int)rrange(l, n);
            if (trace) std::printf("it=%d op=%d prod l=%d r=%d\n", it, op, l, r);
            Info g = t.prod(l, r), w = fold(b, l, r);
            if (!(g == w)) {
                if (trace) { std::printf("  tree prod = "); prinfo(g); std::printf("  brute prod = "); prinfo(w); std::printf("\n"); }
                fail_msg("lazy prod mismatch", n, it);
            }
            c_prod++;
        } else if (op < 64) {
            int p = (int)rrange(0, n - 1);
            if (!(t.get(p) == b[p])) fail_msg("lazy get mismatch", n, it);
            c_get++;
        } else if (op < 79) {
            int l = (int)rrange(0, n);
            long long par = Pol::randParam(n);
            Info acc = Info::e();
            int r = l;
            while (r < n && Pol::predR(acc + b[r], par)) { acc = acc + b[r]; r++; }
            auto f = [&](const Info& s) { return Pol::predR(s, par); };
            int got = t.max_right(l, f);
            if (got != r) fail_num("lazy max_right result", got, r, n, it);
            if (!Pol::predR(t.prod(l, got), par)) fail_msg("max_right contract f(prod(l,ret))==false", n, it);
            if (got < n && Pol::predR(t.prod(l, got + 1), par)) fail_msg("max_right not maximal", n, it);
            c_mr++;
        } else if (op < 94) {
            int r = (int)rrange(0, n);
            long long par = Pol::randParam(n);
            Info acc = Info::e();
            int l2 = r;
            while (l2 > 0 && Pol::predL(b[l2 - 1] + acc, par)) { acc = b[l2 - 1] + acc; l2--; }
            auto f = [&](const Info& s) { return Pol::predL(s, par); };
            int got = t.min_left(r, f);
            if (got != l2) fail_num("lazy min_left result", got, l2, n, it);
            if (!Pol::predL(t.prod(got, r), par)) fail_msg("min_left contract f(prod(ret,r))==false", n, it);
            if (got > 0 && Pol::predL(t.prod(got - 1, r), par)) fail_msg("min_left not minimal", n, it);
            c_ml++;
        } else {
            if (!(t.all_prod() == fold(b, 0, n))) fail_msg("lazy all_prod mismatch", n, it);
            c_all++;
        }
        // every op: whole-tree check via all_prod (catches tag corruption)
        if (!(t.all_prod() == fold(b, 0, n))) fail_msg("per-op all_prod mismatch", n, it);
        if ((it & 63) == 63) {
            for (int i = 0; i < n; i++)
                if (!(t.get(i) == b[i])) fail_msg("full sweep get mismatch", n, it);
            for (int i = 0; i < n; i++)
                if (!(t.prod(i, i + 1) == b[i])) fail_msg("full sweep prod(i,i+1) mismatch", n, it);
        }
    }
    std::printf("PASS [%s] seed=%llu n=%d iters=%d applyR=%lld applyP=%lld set=%lld prod=%lld get=%lld maxR=%lld minL=%lld allP=%lld\n",
                name, (unsigned long long)seed, n, iters, c_ar, c_ap, c_set, c_prod, c_get, c_mr, c_ml, c_all);
}

int main(int argc, char** argv) {
    int mode = 0;  // 0 default, 1 big, 2 edge, 3 huge
    int seeds = 150;
    if (const char* ts = std::getenv("FUZZ_TRACE_SEED")) g_trace_seed = std::atoi(ts);
    if (argc > 1) {
        if (!std::strcmp(argv[1], "big")) mode = 1;
        else if (!std::strcmp(argv[1], "edge")) mode = 2;
        else if (!std::strcmp(argv[1], "huge")) mode = 3;
        else seeds = std::atoi(argv[1]);
    }

    if (mode == 3) {
        g_nmax = 100000;
        for (int s = 1; s <= 5; s++) {
            run_lazy<LSumAddPol>((std::uint64_t)s, 40, "LSUMADD", -1);
            run_lazy<LSumAssignPol>((std::uint64_t)s, 40, "LSUMASSIGN", -1);
            run_lazy<LSumNNPol>((std::uint64_t)s, 40, "LSUMNN", -1);
            run_lazy<LMatPol>((std::uint64_t)s, 40, "LMATCONJ", -1);
        }
        std::printf("ALL PASS (huge mode)\n");
    } else if (mode == 1) {
        g_nmax = 2500;
        for (int s = 1; s <= 12; s++) {
            run_lazy<LSumAddPol>((std::uint64_t)s, 150, "LSUMADD", -1);
            run_lazy<LSumAssignPol>((std::uint64_t)s, 150, "LSUMASSIGN", -1);
            run_lazy<LSumNNPol>((std::uint64_t)s, 150, "LSUMNN", -1);
            run_lazy<LMatPol>((std::uint64_t)s, 150, "LMATCONJ", -1);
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
            int iters = n <= 128 ? 2000 : 400;
            run_lazy<LSumAddPol>((std::uint64_t)(1000 + k), iters, "LSUMADD", n);
            run_lazy<LSumAssignPol>((std::uint64_t)(2000 + k), iters, "LSUMASSIGN", n);
            run_lazy<LSumNNPol>((std::uint64_t)(3000 + k), iters, "LSUMNN", n);
            run_lazy<LMatPol>((std::uint64_t)(4000 + k), iters, "LMATCONJ", n);
        }
        std::printf("ALL PASS (edge mode)\n");
    } else {
        g_nmax = 48;
        for (int s = 1; s <= seeds; s++) {
            run_lazy<LSumAddPol>((std::uint64_t)s, 1200, "LSUMADD", -1);
            run_lazy<LSumAssignPol>((std::uint64_t)s, 1200, "LSUMASSIGN", -1);
            run_lazy<LSumNNPol>((std::uint64_t)s, 1200, "LSUMNN", -1);
            run_lazy<LMatPol>((std::uint64_t)s, 1200, "LMATCONJ", -1);
        }
        std::printf("ALL PASS (%d seeds)\n", seeds);
    }
    return 0;
}
