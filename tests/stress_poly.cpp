// stress_poly.cpp — independent verification of poly.hpp, by mathematical identity.
//
// Nothing here re-implements the library's algorithms.  Every reference value is computed with a
// slow, obviously-correct method in plain mint arithmetic: schoolbook multiplication, schoolbook
// long division, the O(n^2) series-inverse recurrence, the O(n^2) series-exp recurrence and the
// O(k * deg q) linear-recurrence DP for the coefficients of p/q.
//
//   (1) poly_inv      a * inv == 1 (mod x^n)                       random a with a[0] != 0
//   (2) poly_divmod   b*q + r == a exactly, deg r < deg b          deg a <,=,> deg b, |b| = 1
//   (3) poly_ln       (ln a)' == a'/a, ln(1) == 0, ln(ab) == ln a + ln b
//   (4) poly_exp      ln(exp a) == a, exp(a)[0] == 1, (exp a)' == a' * exp a
//   (5) poly_sqrt     s*s == a (mod x^n), s[0] == 1, sqrt(a*a) == a
//   (6) poly_pow      vs repeated squaring (small k), vs exp(k ln a) and vs the binomial series
//                     sum_j C(k,j) b^j (large k), and pow(a,k)pow(a,m) == pow(a,k+m)
//   (7) bostan_mori   vs the linear-recurrence DP and vs naive truncated division, incl. zero answers
//   (8) edge cases    n = 1, length-1 inputs, zero polynomials, n > |input|, n not a power of two
//
// Build:  clang++ -std=c++17 -O2 -I .. stress_poly.cpp -o stress_poly
//         clang++ -std=c++17 -O2 -g -fsanitize=address,undefined -I .. stress_poly.cpp -o stress_poly_san
//         clang++ -std=c++17 -O2 -DCONV_FAST -I .. stress_poly.cpp -o stress_poly_fast   (other conv core)
// Run:    ./stress_poly [scale]        (scale multiplies the random repetition counts, default 1)
#ifdef CONV_FAST
#include "conv_fast.hpp"      // must come first: poly.hpp then builds on that core
#endif
#include "poly.hpp"
#include "poly_extra.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <utility>
#include <vector>

static std::mt19937_64 RNG(20261030ULL);
static const char *G_op = "";
static int G_n = -1, G_idx = -1;

[[noreturn]] static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s] n=%d index=%d: %s\n", G_op, G_n, G_idx, msg.c_str());
    std::exit(1);
}
static void ok(const char *op) { std::printf("  %-24s OK\n", op); }

// ---------------------------------------------------------------------------- reference toolkit

template <int P>
static mint<P> at(const std::vector<mint<P>> &a, int i) {
    return (i >= 0 && i < (int)a.size()) ? a[i] : mint<P>(0);
}

template <int P>
static std::vector<mint<P>> trim(std::vector<mint<P>> a) {
    while (!a.empty() && a.back().val() == 0) a.pop_back();
    return a;
}

template <int P>
static int deg(const std::vector<mint<P>> &a) {                       // -1 for the zero polynomial
    int d = (int)a.size() - 1;
    while (d >= 0 && a[d].val() == 0) d--;
    return d;
}

// schoolbook product, no truncation
template <int P>
static std::vector<mint<P>> naive_mul(const std::vector<mint<P>> &a, const std::vector<mint<P>> &b) {
    if (a.empty() || b.empty()) return {};
    std::vector<mint<P>> c(a.size() + b.size() - 1, mint<P>(0));
    for (size_t i = 0; i < a.size(); i++) {
        mint<P> ai = a[i];
        if (ai.val() == 0) continue;
        for (size_t j = 0; j < b.size(); j++) c[i + j] += ai * b[j];
    }
    return c;
}

// schoolbook product truncated to the first n coefficients
template <int P>
static std::vector<mint<P>> trunc_mul(const std::vector<mint<P>> &a, const std::vector<mint<P>> &b, int n) {
    if (a.empty() || b.empty() || n <= 0) return {};
    std::vector<mint<P>> c(std::min<size_t>((size_t)n, a.size() + b.size() - 1), mint<P>(0));
    for (size_t i = 0; i < a.size() && (int)i < n; i++) {
        mint<P> ai = a[i];
        if (ai.val() == 0) continue;
        size_t jmax = std::min(b.size(), (size_t)n - i);
        for (size_t j = 0; j < jmax; j++) c[i + j] += ai * b[j];
    }
    return c;
}

// derivative, truncated to n coefficients
template <int P>
static std::vector<mint<P>> deriv_ref(const std::vector<mint<P>> &a, int n) {
    std::vector<mint<P>> d(n, mint<P>(0));
    for (int i = 0; i < n; i++) d[i] = at(a, i + 1) * mint<P>((long long)(i + 1));
    return d;
}

// 1/a by the O(n^2) coefficient recurrence  (needs a[0] != 0)
template <int P>
static std::vector<mint<P>> naive_inv(const std::vector<mint<P>> &a, int n) {
    std::vector<mint<P>> r(n, mint<P>(0));
    mint<P> i0 = a[0].inv();
    r[0] = i0;
    for (int i = 1; i < n; i++) {
        mint<P> s(0);
        for (int j = 1; j <= i && j < (int)a.size(); j++) s += a[j] * r[i - j];
        r[i] = -s * i0;
    }
    return r;
}

// (ln a)' == a'/a mod x^(n-1), with a'/a built two ways: the O(n^2) series-inverse recurrence and
// the library's own poly_inv (the two must agree — that is the identity as stated, made independent).
template <int P>
static void check_ln_identity(const std::vector<mint<P>> &a, const std::vector<mint<P>> &lg, int n) {
    if (n <= 1) return;
    auto ia_naive = naive_inv(a, n);
    auto ia_api = poly_inv(a, n);
    for (int i = 0; i < n; i++)
        if (at(ia_naive, i) != at(ia_api, i)) { G_idx = i; fail("poly_inv(a,n) != the O(n^2) series inverse"); }
    auto ref = trunc_mul(deriv_ref(a, n - 1), ia_naive, n - 1);
    auto got = deriv_ref(lg, n - 1);
    for (int i = 0; i < n - 1; i++)
        if (at(got, i) != at(ref, i)) { G_idx = i; fail("(ln a)' != a'/a mod x^(n-1)"); }
}

// schoolbook long division
template <int P>
static void naive_divmod(const std::vector<mint<P>> &a, const std::vector<mint<P>> &b,
                         std::vector<mint<P>> &q, std::vector<mint<P>> &r) {
    std::vector<mint<P>> A = trim(a), B = trim(b);
    q.clear();
    if (B.empty()) { r.clear(); return; }              // never called with b == 0
    if (A.size() < B.size()) { r = A; return; }
    int nq = (int)A.size() - (int)B.size() + 1;
    q.assign(nq, mint<P>(0));
    r = A;
    mint<P> ib = B.back().inv();
    for (int i = nq - 1; i >= 0; i--) {
        mint<P> c = r[i + (int)B.size() - 1] * ib;
        q[i] = c;
        if (c.val() == 0) continue;
        for (int j = 0; j < (int)B.size(); j++) r[i + j] -= c * B[j];
    }
    r.resize(B.size() - 1);
    r = trim(r);
}

// coefficients c_0..c_K of p/q by the linear recurrence  q_0 c_i = p_i - sum_{j>=1} q_j c_{i-j}
template <int P>
static std::vector<mint<P>> naive_series_div(const std::vector<mint<P>> &p, const std::vector<mint<P>> &q, int K) {
    std::vector<mint<P>> c(K + 1, mint<P>(0));
    mint<P> iq0 = q[0].inv();
    for (int i = 0; i <= K; i++) {
        mint<P> s = at(p, i);
        for (int j = 1; j <= i && j < (int)q.size(); j++) s -= q[j] * c[i - j];
        c[i] = s * iq0;
    }
    return c;
}

// a^k by repeated squaring with schoolbook truncated multiplication (any a, small k)
template <int P>
static std::vector<mint<P>> naive_pow(const std::vector<mint<P>> &a, long long k, int n) {
    std::vector<mint<P>> r{mint<P>(1)}, base = a;
    if ((int)base.size() > n) base.resize(n);
    while (k > 0) {
        if (k & 1) r = trunc_mul(r, base, n);
        k >>= 1;
        if (k) base = trunc_mul(base, base, n);
    }
    return r;
}

// (1 + b)^k = sum_j C(k,j) b^j truncated to n terms — a large-k reference that needs no exp/ln
template <int P>
static std::vector<mint<P>> naive_pow_unit(const std::vector<mint<P>> &a, long long k, int n) {
    std::vector<mint<P>> b = a;
    while ((int)b.size() < n) b.push_back(mint<P>(0));
    b[0] -= mint<P>(1);                                  // a[0] == 1  =>  b[0] == 0
    std::vector<mint<P>> res(n, mint<P>(0)), pw(n, mint<P>(0));
    pw[0] = mint<P>(1);
    mint<P> binom(1);
    for (int j = 0; j < n; j++) {
        if (j > 0) {
            binom = binom * mint<P>(k - (long long)j + 1) / mint<P>((long long)j);
            pw = trunc_mul(pw, b, n);
            pw.resize(n);
        }
        for (int i = 0; i < n; i++) res[i] += binom * pw[i];
    }
    return res;
}

// ---------------------------------------------------------------------------- reporting helpers

template <int P>
static void expect_exact(const char *what, const std::vector<mint<P>> &got, const std::vector<mint<P>> &want) {
    size_t n = std::max(got.size(), want.size());
    for (size_t i = 0; i < n; i++)
        if (at(got, (int)i) != at(want, (int)i)) {
            G_idx = (int)i;
            fail(std::string(what) + ": got " + std::to_string(at(got, (int)i).val()) +
                 " want " + std::to_string(at(want, (int)i).val()));
        }
}

template <int P>
static void expect_trunc(const char *what, const std::vector<mint<P>> &got, const std::vector<mint<P>> &want, int n) {
    for (int i = 0; i < n; i++)
        if (at(got, i) != at(want, i)) {
            G_idx = i;
            fail(std::string(what) + ": got " + std::to_string(at(got, i).val()) +
                 " want " + std::to_string(at(want, i).val()));
        }
}

// ---------------------------------------------------------------------------- random inputs

template <int P>
static std::vector<mint<P>> rnd(int len) {
    std::vector<mint<P>> a(len < 1 ? 1 : len);
    for (auto &x : a) x = mint<P>((long long)(RNG() % (unsigned long long)P));
    return a;
}

template <int P>
static std::vector<mint<P>> rnd_unit(int len) {                        // a[0] != 0
    auto a = rnd<P>(len);
    a[0] = mint<P>((long long)(1 + RNG() % (unsigned long long)(P - 1)));
    return a;
}

template <int P>
static std::vector<mint<P>> rnd_lead(int len) {                        // a.back() != 0
    auto a = rnd<P>(len);
    a.back() = mint<P>((long long)(1 + RNG() % (unsigned long long)(P - 1)));
    return a;
}

static int rnd_len(int n) { return 1 + int(RNG() % (unsigned)n); }

// ---------------------------------------------------------------------------- poly_add / sub / mul / deriv / integ

template <int P>
static void block_basic(int scale) {
    using Z = mint<P>;

    G_op = "poly_add/poly_sub";
    for (int rep = 0; rep < 30 * scale; rep++) {
        int la = 1 + int(RNG() % 200), lb = 1 + int(RNG() % 200);
        auto a = rnd<P>(la), b = rnd<P>(lb);
        G_n = std::max(la, lb);
        G_idx = -1;
        auto s = poly_add(a, b), d = poly_sub(a, b);
        for (int i = 0; i < G_n; i++) {
            if (at(s, i) != at(a, i) + at(b, i)) { G_idx = i; fail("poly_add coefficient"); }
            if (at(d, i) != at(a, i) - at(b, i)) { G_idx = i; fail("poly_sub coefficient"); }
        }
        for (size_t i = (size_t)G_n; i < s.size(); i++)
            if (s[i].val() != 0) { G_idx = (int)i; fail("poly_add: nonzero coefficient past max(|a|,|b|)"); }
        for (size_t i = (size_t)G_n; i < d.size(); i++)
            if (d[i].val() != 0) { G_idx = (int)i; fail("poly_sub: nonzero coefficient past max(|a|,|b|)"); }
    }
    {   // all-zero polynomial
        std::vector<Z> z(40, Z(0)), x = rnd<P>(25);
        G_n = 40; G_idx = -1;
        expect_exact("poly_add: 0 + a", poly_add(z, x), x);
        expect_exact("poly_add: 0 + 0", poly_add(z, z), z);
        expect_exact("poly_sub: a - a", poly_sub(x, x), std::vector<Z>{});
        expect_exact("poly_sub: 0 - 0", poly_sub(z, z), z);
        std::vector<Z> neg(x.size());
        for (size_t i = 0; i < x.size(); i++) neg[i] = -x[i];
        expect_exact("poly_sub: 0 - a", poly_sub(z, x), neg);
    }
    ok("poly_add/poly_sub");

    G_op = "poly_mul";
    std::vector<int> sizes = {1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33,
                              63, 64, 65, 100, 127, 128, 129, 255, 256, 257, 500, 1000, 1024, 1025};
    for (int la : sizes) {
        int lb = 1 + int(RNG() % 300);
        auto a = rnd<P>(la), b = rnd<P>(lb);
        G_n = la + lb - 1; G_idx = -1;
        expect_exact("poly_mul", poly_mul(a, b), naive_mul(a, b));
        // aliasing: both arguments are the same object
        if (la <= 512) {
            auto sq = poly_mul(a, a);
            expect_exact("poly_mul: a*a", sq, naive_mul(a, a));
        }
    }
    for (int rep = 0; rep < 5 * scale; rep++) {          // sparse inputs
        int la = 1 + int(RNG() % 400), lb = 1 + int(RNG() % 400);
        auto a = rnd<P>(la), b = rnd<P>(lb);
        for (int i = 0; i < la; i++) if (RNG() % 4) a[i] = Z(0);
        for (int i = 0; i < lb; i++) if (RNG() % 4) b[i] = Z(0);
        G_n = la + lb - 1; G_idx = -1;
        expect_exact("poly_mul (sparse)", poly_mul(a, b), naive_mul(a, b));
    }
    ok("poly_mul");

    G_op = "poly_deriv/poly_integ";
    for (int rep = 0; rep < 20 * scale; rep++) {
        int L = 1 + int(RNG() % 300);
        auto a = rnd<P>(L);
        G_n = L; G_idx = -1;
        std::vector<Z> rd(L > 1 ? L - 1 : 0);
        for (int i = 0; i + 1 < L; i++) rd[i] = a[i + 1] * Z(i + 1);
        expect_exact("poly_deriv", poly_deriv(a), rd);
        std::vector<Z> ri(L + 1, Z(0));
        for (int i = 0; i < L; i++) ri[i + 1] = a[i] / Z(i + 1);
        expect_exact("poly_integ", poly_integ(a), ri);
        std::vector<Z> want = a;
        want[0] = Z(0);
        expect_exact("poly_integ(poly_deriv(a)) == a - a[0]", poly_integ(poly_deriv(a)), want);
    }
    {   // constant polynomial: derivative is zero, integral is [0, c]
        std::vector<Z> c{Z(7)};
        G_n = 1; G_idx = -1;
        expect_exact("poly_deriv of a constant", poly_deriv(c), std::vector<Z>{});
        expect_exact("poly_integ of a constant", poly_integ(c), (std::vector<Z>{Z(0), Z(7)}));
        std::vector<Z> z(10, Z(0));
        expect_exact("poly_deriv of 0", poly_deriv(z), std::vector<Z>{});
    }
    ok("poly_deriv/poly_integ");
}

// ---------------------------------------------------------------------------- (1) poly_inv

template <int P>
static void block_inv(const std::vector<int> &sizes, int scale) {
    using Z = mint<P>;
    G_op = "poly_inv";
    for (int n : sizes) {
        for (int rep = 0; rep < scale; rep++) {
            int L = rnd_len(2 * n);
            auto a = rnd_unit<P>(L);
            G_n = n; G_idx = -1;
            auto inv = poly_inv(a, n);
            auto prod = trunc_mul(a, inv, n);
            for (int i = 0; i < n; i++) {
                Z want = i == 0 ? Z(1) : Z(0);
                if (at(prod, i) != want) { G_idx = i; fail("a * poly_inv(a,n) != 1 mod x^n"); }
            }
            if (at(inv, 0) * a[0] != Z(1)) { G_idx = 0; fail("a[0] * inv[0] != 1"); }
            if (n <= 1025) {                                  // double inverse
                auto back = poly_inv(inv, n);
                for (int i = 0; i < n; i++)
                    if (at(back, i) != at(a, i)) { G_idx = i; fail("poly_inv(poly_inv(a,n),n) != a mod x^n"); }
            }
        }
    }
    {   // n = 1 and a constant input
        auto a = rnd_unit<P>(1);
        G_n = 1; G_idx = -1;
        auto inv = poly_inv(a, 1);
        if (at(inv, 0) * a[0] != Z(1)) { G_idx = 0; fail("n=1: inv[0] != 1/a[0]"); }
        // a = [1] : inverse is 1
        auto one = poly_inv(std::vector<Z>{Z(1)}, 100);
        for (int i = 0; i < 100; i++)
            if (at(one, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("poly_inv([1],100) != 1"); }
    }
    ok("poly_inv");
}

// ---------------------------------------------------------------------------- (2) poly_divmod

template <int P>
static void check_divmod(const std::vector<mint<P>> &a, const std::vector<mint<P>> &b, int label_n) {
    using Z = mint<P>;
    G_n = label_n; G_idx = -1;
    auto qr = poly_divmod(a, b);
    const std::vector<Z> &q = qr.first, &r = qr.second;

    auto bq = naive_mul(b, q);                       // b*q + r, by schoolbook multiplication
    std::vector<Z> sum(std::max(bq.size(), r.size()), Z(0));
    for (size_t i = 0; i < bq.size(); i++) sum[i] += bq[i];
    for (size_t i = 0; i < r.size(); i++) sum[i] += r[i];
    size_t L = std::max(sum.size(), a.size());
    for (size_t i = 0; i < L; i++)
        if (at(sum, (int)i) != at(a, (int)i)) { G_idx = (int)i; fail("b*q + r != a"); }

    if (deg(r) >= deg(b)) { G_idx = deg(r); fail("deg(r) >= deg(b)"); }

    std::vector<Z> qq, rr;                            // the quotient/remainder are unique
    naive_divmod(a, b, qq, rr);
    expect_exact("poly_divmod: q differs from schoolbook long division", q, qq);
    expect_exact("poly_divmod: r differs from schoolbook long division", r, rr);
}

template <int P>
static void block_divmod(int scale) {
    using Z = mint<P>;
    G_op = "poly_divmod";
    for (int rep = 0; rep < 20 * scale; rep++) {                     // random degrees
        int da = int(RNG() % 300), db = int(RNG() % 300);
        auto a = rnd<P>(da + 1), b = rnd_lead<P>(db + 1);
        check_divmod(a, b, std::max(da, db) + 1);
    }
    for (int rep = 0; rep < 10 * scale; rep++) {                     // deg a < deg b
        int db = 2 + int(RNG() % 200), da = int(RNG() % (unsigned)db);
        auto a = rnd<P>(da + 1), b = rnd_lead<P>(db + 1);
        check_divmod(a, b, db + 1);
    }
    for (int rep = 0; rep < 10 * scale; rep++) {                     // deg a == deg b
        int d = int(RNG() % 200);
        auto a = rnd_lead<P>(d + 1), b = rnd_lead<P>(d + 1);
        check_divmod(a, b, d + 1);
    }
    for (int rep = 0; rep < 10 * scale; rep++) {                     // b of length 1
        int da = int(RNG() % 300);
        auto a = rnd<P>(da + 1), b = rnd_unit<P>(1);
        check_divmod(a, b, da + 1);
    }
    {   // degenerate corners
        auto a = rnd_lead<P>(50), b = rnd_lead<P>(20);
        std::vector<Z> zero(30, Z(0));
        check_divmod(zero, b, 30);                                    // a == 0
        check_divmod(a, b, 50);
        check_divmod(a, std::vector<Z>{Z(1)}, 50);                    // b == 1
        std::vector<Z> tiny{Z(5)};
        check_divmod(tiny, b, 1);                                     // deg a = 0 < deg b
        check_divmod(b, tiny, 20);                                    // b constant
    }
    ok("poly_divmod");
}

// ---------------------------------------------------------------------------- (3) poly_ln

template <int P>
static void block_ln(const std::vector<int> &sizes, int scale) {
    using Z = mint<P>;
    G_op = "poly_ln";
    for (int n : sizes) {
        for (int rep = 0; rep < scale; rep++) {
            auto a = rnd<P>(rnd_len(2 * n));
            a[0] = Z(1);
            G_n = n; G_idx = -1;
            auto lg = poly_ln(a, n);
            if (at(lg, 0) != Z(0)) { G_idx = 0; fail("poly_ln: constant term != 0 for a[0] == 1"); }
            check_ln_identity(a, lg, n);
        }
    }
    for (int n : {1, 2, 3, 7, 64, 100, 257, 1000, 4096}) {              // ln(1) == 0
        G_n = n; G_idx = -1;
        auto z = poly_ln(std::vector<Z>{Z(1)}, n);
        for (int i = 0; i < n; i++) if (at(z, i) != Z(0)) { G_idx = i; fail("ln(1) != 0"); }
    }
    for (int rep = 0; rep < 5 * scale; rep++) {                          // ln(ab) == ln a + ln b
        int n = 1 + int(RNG() % 100);
        auto a = rnd<P>(1 + int(RNG() % 30));
        auto b = rnd<P>(1 + int(RNG() % 30));
        a[0] = Z(1), b[0] = Z(1);
        G_n = n; G_idx = -1;
        auto lhs = poly_ln(poly_mul(a, b), n);
        auto rhs = poly_add(poly_ln(a, n), poly_ln(b, n));
        for (int i = 0; i < n; i++)
            if (at(lhs, i) != at(rhs, i)) { G_idx = i; fail("ln(a*b) != ln a + ln b"); }
    }
    ok("poly_ln");
}

// ---------------------------------------------------------------------------- (4) poly_exp

template <int P>
static void block_exp(const std::vector<int> &sizes, int scale) {
    using Z = mint<P>;
    G_op = "poly_exp";
    for (int n : sizes) {
        for (int rep = 0; rep < scale; rep++) {
            auto a = rnd<P>(rnd_len(2 * n));
            a[0] = Z(0);
            G_n = n; G_idx = -1;
            auto e = poly_exp(a, n);
            if (at(e, 0) != Z(1)) { G_idx = 0; fail("poly_exp: constant term != 1"); }
            auto back = poly_ln(e, n);                       // ln(exp a) == a
            for (int i = 0; i < n; i++)
                if (at(back, i) != at(a, i)) { G_idx = i; fail("poly_ln(poly_exp(a,n),n) != a mod x^n"); }
            if (n > 1) {                                     // (exp a)' == a' * exp a
                auto ref = trunc_mul(deriv_ref(a, n - 1), e, n - 1);
                auto got = deriv_ref(e, n - 1);
                for (int i = 0; i < n - 1; i++)
                    if (at(got, i) != at(ref, i)) { G_idx = i; fail("(exp a)' != a' * exp a mod x^(n-1)"); }
            }
        }
    }
    {   // exp(0) == 1
        std::vector<Z> z(64, Z(0));
        G_n = 100; G_idx = -1;
        auto e = poly_exp(z, 100);
        for (int i = 0; i < 100; i++)
            if (at(e, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("poly_exp(0,100) != 1"); }
        // n = 1
        auto e1 = poly_exp(std::vector<Z>{Z(0)}, 1);
        if (at(e1, 0) != Z(1)) { G_idx = 0; fail("n=1: exp(0)[0] != 1"); }
    }
    ok("poly_exp");
}

// ---------------------------------------------------------------------------- (5) poly_sqrt

template <int P>
static void block_sqrt(const std::vector<int> &sizes, int scale) {
    using Z = mint<P>;
    G_op = "poly_sqrt";
    for (int n : sizes) {
        for (int rep = 0; rep < scale; rep++) {
            auto a = rnd<P>(rnd_len(2 * n));
            a[0] = Z(1);
            G_n = n; G_idx = -1;
            auto s = poly_sqrt(a, n);
            if (at(s, 0) != Z(1)) { G_idx = 0; fail("poly_sqrt: s[0] != 1 (not the principal root)"); }
            auto sq = trunc_mul(s, s, n);
            for (int i = 0; i < n; i++)
                if (at(sq, i) != at(a, i)) { G_idx = i; fail("s*s != a mod x^n"); }
            if (n <= 1025) {                                 // the principal root of a^2 is a
                auto s2 = poly_sqrt(poly_mul(a, a), n);
                for (int i = 0; i < n; i++)
                    if (at(s2, i) != at(a, i)) { G_idx = i; fail("poly_sqrt(a*a,n) != a mod x^n"); }
            }
        }
    }
    {   // sqrt(1) == 1, n = 1
        auto one = poly_sqrt(std::vector<Z>{Z(1)}, 100);
        G_n = 100; G_idx = -1;
        for (int i = 0; i < 100; i++)
            if (at(one, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("poly_sqrt([1],100) != 1"); }
        auto s1 = poly_sqrt(std::vector<Z>{Z(1)}, 1);
        if (at(s1, 0) != Z(1)) { G_idx = 0; fail("n=1: sqrt(1)[0] != 1"); }
    }
    ok("poly_sqrt");
}

// ---------------------------------------------------------------------------- (6) poly_pow

template <int P>
static void block_pow(int scale) {
    using Z = mint<P>;
    G_op = "poly_pow";

    // (a) small k against repeated squaring with schoolbook truncated multiplication
    const long long small_k[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 15, 16, 17, 31, 32, 63, 64, 100};
    const int small_k_n = int(sizeof(small_k) / sizeof(small_k[0]));
    const int ns[] = {1, 2, 3, 4, 5, 7, 8, 9, 16, 17, 31, 32, 33, 64, 65, 100, 127, 128, 257};
    const int ns_n = int(sizeof(ns) / sizeof(ns[0]));
    for (int rep = 0; rep < 20 * scale; rep++) {
        int n = ns[int(RNG() % (unsigned)ns_n)];
        auto a = rnd_unit<P>(rnd_len(2 * n));
        long long k = small_k[int(RNG() % (unsigned)small_k_n)];
        G_n = n; G_idx = -1;
        expect_trunc("poly_pow vs repeated squaring", poly_pow(a, k, n), naive_pow(a, k, n), n);
    }

    // (b) large k with a[0] == 1: vs exp(k ln a) and vs the binomial series
    const long long big_k[] = {1000, 123456, 1000000007LL, (long long)P - 1, 1000000000000000000LL};
    const int big_k_n = int(sizeof(big_k) / sizeof(big_k[0]));
    for (int rep = 0; rep < 8 * scale; rep++) {
        int n = 1 + int(RNG() % 128);
        auto a = rnd<P>(1 + int(RNG() % 40));
        a[0] = Z(1);
        long long k = big_k[int(RNG() % (unsigned)big_k_n)];
        G_n = n; G_idx = -1;
        auto got = poly_pow(a, k, n);
        auto la = poly_ln(a, n);
        std::vector<Z> ka(n, Z(0));
        Z kz(k);
        for (int i = 0; i < n; i++) ka[i] = at(la, i) * kz;
        expect_trunc("poly_pow vs poly_exp(k * poly_ln(a))", got, poly_exp(ka, n), n);
        expect_trunc("poly_pow vs binomial series sum_j C(k,j) b^j", got, naive_pow_unit(a, k, n), n);
        // pow(a,k) * pow(a,m) == pow(a,k+m)
        long long m = 12345;
        auto p1 = poly_pow(a, k, n), p2 = poly_pow(a, m, n), p3 = poly_pow(a, k + m, n);
        expect_trunc("poly_pow(a,k)*poly_pow(a,m) != poly_pow(a,k+m)",
                     trunc_mul(p1, p2, n), p3, n);
    }

    // (c) k = 0 and k = 1 at a few sizes
    for (int n : {1, 2, 5, 17, 100, 257, 1000}) {
        auto a = rnd_unit<P>(rnd_len(n));
        G_n = n; G_idx = -1;
        auto p0 = poly_pow(a, 0, n);
        for (int i = 0; i < n; i++)
            if (at(p0, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("poly_pow(a,0,n) != 1"); }
        expect_trunc("poly_pow(a,1,n) != a", poly_pow(a, 1, n), a, n);
    }
    ok("poly_pow");
}

// ---------------------------------------------------------------------------- (7) bostan_mori

template <int P>
static void bostan_case(const std::vector<mint<P>> &p, const std::vector<mint<P>> &q,
                        const std::vector<mint<P>> &ref, const std::vector<int> &ks) {
    for (int k : ks) {
        G_n = k; G_idx = k;
        auto got = bostan_mori(p, q, k);
        if (got != at(ref, k))
            fail("coefficient of x^k: got " + std::to_string(got.val()) +
                 " want " + std::to_string(at(ref, k).val()));
    }
}

template <int P>
static void block_bostan(int scale) {
    using Z = mint<P>;
    G_op = "bostan_mori";

    // (a) small k, checked against BOTH the recurrence DP and naive truncated division p * (1/q)
    for (int rep = 0; rep < 8 * scale; rep++) {
        int dq = 1 + int(RNG() % 8);
        int dp = int(RNG() % (unsigned)(dq + 1));            // deg p < deg q
        auto q = rnd_unit<P>(dq + 1);
        auto p = rnd<P>(dp + 1);
        int K = 60;
        auto dp_ref = naive_series_div(p, q, K);
        auto tdiv_ref = trunc_mul(p, naive_inv(q, K + 1), K + 1);
        G_n = K; G_idx = -1;
        for (int i = 0; i <= K; i++)
            if (at(dp_ref, i) != at(tdiv_ref, i)) { G_idx = i; fail("internal: DP != truncated division"); }
        std::vector<int> ks;
        for (int i = 0; i <= K; i++) ks.push_back(i);
        bostan_case(p, q, dp_ref, ks);
    }

    // (b) k up to a few thousand, against the linear-recurrence DP
    for (int rep = 0; rep < 3 * scale; rep++) {
        int dq = 1 + int(RNG() % 30);
        int dp = int(RNG() % (unsigned)(dq + 1));
        auto q = rnd_unit<P>(dq + 1);
        auto p = rnd<P>(dp + 1);
        int K = 3000;
        auto ref = naive_series_div(p, q, K);
        std::vector<int> ks = {0, 1, 2, 3, 17, 100, 999, 1000, 1500, 2999, 3000};
        for (int i = 0; i < 20; i++) ks.push_back(int(RNG() % (unsigned)(K + 1)));
        bostan_case(p, q, ref, ks);
    }

    // (c) high-degree q
    for (int rep = 0; rep < 2 * scale; rep++) {
        int dq = 200 + int(RNG() % 100);
        auto q = rnd_unit<P>(dq + 1);
        auto p = rnd<P>(1 + int(RNG() % (unsigned)dq));
        int K = 5000;
        auto ref = naive_series_div(p, q, K);
        std::vector<int> ks = {0, 1, 2, 500, 2500, 4999, 5000};
        bostan_case(p, q, ref, ks);
    }

    // (d) answers that are zero, including k = 0
    {
        std::vector<Z> zero_p{Z(0)}, one_q{Z(1)};
        G_n = 0; G_idx = 0;
        if (bostan_mori(zero_p, one_q, 0) != Z(0)) fail("p=0, q=1, k=0: expected 0");
        if (bostan_mori(zero_p, one_q, 7) != Z(0)) fail("p=0, q=1, k=7: expected 0");
        // p/q = x/(1+x) = x - x^2 + x^3 - ...  -> c_0 = 0
        std::vector<Z> p1{Z(0), Z(1)}, q1{Z(1), Z(1)};
        G_n = 0; G_idx = 0;
        if (bostan_mori(p1, q1, 0) != Z(0)) fail("x/(1+x), k=0: expected 0");
        auto ref = naive_series_div(p1, q1, 50);
        for (int k = 0; k <= 50; k++)
            if (bostan_mori(p1, q1, k) != ref[k]) { G_n = k; G_idx = k; fail("x/(1+x) coefficient"); }
        // p = x^2 * something: c_0 = c_1 = 0
        std::vector<Z> p2{Z(0), Z(0), Z(5), Z(3)}, q2{Z(1), Z(2), Z(4)};
        auto ref2 = naive_series_div(p2, q2, 80);
        std::vector<int> ks;
        for (int k = 0; k <= 80; k++) ks.push_back(k);
        bostan_case(p2, q2, ref2, ks);
    }

    // (e) k = 0 is always p[0]/q[0]
    for (int rep = 0; rep < 5 * scale; rep++) {
        auto q = rnd_unit<P>(1 + int(RNG() % 40));
        auto p = rnd<P>(1 + int(RNG() % 40));
        G_n = 0; G_idx = 0;
        Z want = p[0] / q[0];
        Z got = bostan_mori(p, q, 0);
        if (got != want) fail("k=0: got " + std::to_string(got.val()) + " want " + std::to_string(want.val()));
    }
    ok("bostan_mori");
}

// ---------------------------------------------------------------------------- (8) edge cases

template <int P>
static void block_edges() {
    using Z = mint<P>;
    G_op = "edges";

    // n = 1
    {
        auto a = rnd_unit<P>(1);
        long long k = 5;
        G_n = 1; G_idx = -1;
        if (at(poly_inv(a, 1), 0) * a[0] != Z(1)) { G_idx = 0; fail("n=1: poly_inv"); }
        if (at(poly_ln(std::vector<Z>{Z(1)}, 1), 0) != Z(0)) { G_idx = 0; fail("n=1: poly_ln(1)"); }
        if (at(poly_exp(std::vector<Z>{Z(0)}, 1), 0) != Z(1)) { G_idx = 0; fail("n=1: poly_exp(0)"); }
        if (at(poly_sqrt(std::vector<Z>{Z(1)}, 1), 0) != Z(1)) { G_idx = 0; fail("n=1: poly_sqrt(1)"); }
        Z want = a[0].pow(k);
        if (at(poly_pow(a, k, 1), 0) != want) { G_idx = 0; fail("n=1: poly_pow"); }
        if (at(poly_mul(a, a), 0) != a[0] * a[0]) { G_idx = 0; fail("n=1: poly_mul"); }
        if (at(poly_deriv(a), 0) != Z(0)) { G_idx = 0; fail("n=1: poly_deriv"); }
        if (at(poly_integ(a), 0) != Z(0) || at(poly_integ(a), 1) != a[0]) { G_idx = 0; fail("n=1: poly_integ"); }
        if (bostan_mori(std::vector<Z>{Z(3)}, std::vector<Z>{Z(2)}, 0) != Z(3) / Z(2))
            { G_idx = 0; fail("n=1: bostan_mori"); }
    }

    // length-1 polynomials through divmod, at every n
    {
        std::vector<Z> a{Z(6)}, b{Z(3)};
        check_divmod(a, b, 1);
        std::vector<Z> a2{Z(1), Z(2), Z(3)};
        check_divmod(a2, b, 3);
    }

    // n larger than the input length, for every series operation
    for (int len : {1, 2, 3}) {
        for (int n : {64, 100, 257, 1000}) {
            auto u = rnd_unit<P>(len);
            G_n = n; G_idx = -1;
            auto inv = poly_inv(u, n);
            auto prod = trunc_mul(u, inv, n);
            for (int i = 0; i < n; i++)
                if (at(prod, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("n > |a|: poly_inv"); }

            auto l = rnd<P>(len);
            l[0] = Z(1);
            auto lg = poly_ln(l, n);
            if (at(lg, 0) != Z(0)) { G_idx = 0; fail("n > |a|: poly_ln constant term"); }
            check_ln_identity(l, lg, n);

            auto e0 = rnd<P>(len);
            e0[0] = Z(0);
            auto e = poly_exp(e0, n);
            if (at(e, 0) != Z(1)) { G_idx = 0; fail("n > |a|: poly_exp constant term"); }
            auto back = poly_ln(e, n);
            for (int i = 0; i < n; i++)
                if (at(back, i) != at(e0, i)) { G_idx = i; fail("n > |a|: ln(exp a) != a"); }

            auto s0 = rnd<P>(len);
            s0[0] = Z(1);
            auto s = poly_sqrt(s0, n);
            auto sq = trunc_mul(s, s, n);
            for (int i = 0; i < n; i++)
                if (at(sq, i) != at(s0, i)) { G_idx = i; fail("n > |a|: s*s != a"); }

            expect_trunc("n > |a|: poly_pow vs repeated squaring", poly_pow(u, 3, n), naive_pow(u, 3, n), n);
        }
    }

    // n not a power of two (3, 5, 7, 100, 255, 257, 1000, 1023, 4095)
    for (int n : {3, 5, 7, 100, 255, 257, 1000, 1023}) {
        auto a = rnd_unit<P>(rnd_len(n));
        G_n = n; G_idx = -1;
        auto inv = poly_inv(a, n);
        auto prod = trunc_mul(a, inv, n);
        for (int i = 0; i < n; i++)
            if (at(prod, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("n not a power of two: poly_inv"); }
    }
    ok("edges (n=1, |a|=1, zero polys, n>|a|, n not a power of two)");
}

// ---------------------------------------------------------------------------- large n

template <int P>
static void block_big() {
    using Z = mint<P>;
    for (int n : {4095, 4096}) {
        int half = n / 2;

        G_op = "poly_mul"; G_n = n; G_idx = -1;
        {
            auto a = rnd<P>(n), b = rnd<P>(half + 1);
            expect_exact("poly_mul at large n", poly_mul(a, b), naive_mul(a, b));
        }

        G_op = "poly_inv"; G_n = n; G_idx = -1;
        {
            auto a = rnd_unit<P>(half + 1);                       // |a| < n as well
            auto inv = poly_inv(a, n);
            auto prod = trunc_mul(a, inv, n);
            for (int i = 0; i < n; i++)
                if (at(prod, i) != (i == 0 ? Z(1) : Z(0))) { G_idx = i; fail("large n: a*inv != 1 mod x^n"); }
        }

        G_op = "poly_divmod"; G_n = n; G_idx = -1;
        {
            auto a = rnd<P>(n), b = rnd_lead<P>(half);
            check_divmod(a, b, n);
        }

        G_op = "poly_ln"; G_n = n; G_idx = -1;
        {
            auto a = rnd<P>(half);
            a[0] = Z(1);
            auto lg = poly_ln(a, n);
            if (at(lg, 0) != Z(0)) { G_idx = 0; fail("large n: ln constant term"); }
            check_ln_identity(a, lg, n);
        }

        G_op = "poly_exp"; G_n = n; G_idx = -1;
        {
            auto a = rnd<P>(half);
            a[0] = Z(0);
            auto e = poly_exp(a, n);
            if (at(e, 0) != Z(1)) { G_idx = 0; fail("large n: exp constant term"); }
            auto back = poly_ln(e, n);
            for (int i = 0; i < n; i++)
                if (at(back, i) != at(a, i)) { G_idx = i; fail("large n: ln(exp a) != a"); }
            auto ref = trunc_mul(deriv_ref(a, n - 1), e, n - 1);
            auto got = deriv_ref(e, n - 1);
            for (int i = 0; i < n - 1; i++)
                if (at(got, i) != at(ref, i)) { G_idx = i; fail("large n: (exp a)' != a' * exp a"); }
        }

        G_op = "poly_sqrt"; G_n = n; G_idx = -1;
        {
            auto a = rnd<P>(half);
            a[0] = Z(1);
            auto s = poly_sqrt(a, n);
            if (at(s, 0) != Z(1)) { G_idx = 0; fail("large n: sqrt s[0] != 1"); }
            auto sq = trunc_mul(s, s, n);
            for (int i = 0; i < n; i++)
                if (at(sq, i) != at(a, i)) { G_idx = i; fail("large n: s*s != a mod x^n"); }
        }

        G_op = "poly_pow"; G_n = n; G_idx = -1;
        {
            auto a = rnd_unit<P>(half);
            expect_trunc("large n: poly_pow(a,2,n)", poly_pow(a, 2, n), naive_pow(a, 2, n), n);
            auto u = rnd<P>(half);
            u[0] = Z(1);
            long long k = 1000000000000000000LL;
            auto got = poly_pow(u, k, n);
            auto la = poly_ln(u, n);
            std::vector<Z> ka(n, Z(0));
            for (int i = 0; i < n; i++) ka[i] = at(la, i) * Z(k);
            expect_trunc("large n: poly_pow vs exp(k ln a)", got, poly_exp(ka, n), n);
        }

        G_op = "bostan_mori"; G_n = n; G_idx = -1;
        {
            auto q = rnd_unit<P>(9);
            auto p = rnd<P>(5);
            auto ref = naive_series_div(p, q, n);
            std::vector<int> ks = {0, 1, 2, n - 1, n};
            bostan_case(p, q, ref, ks);
        }
    }
    ok("large n (4095, 4096)");
}

// ---------------------------------------------------------------------------- driver

template <int P>
static void run_suite(int scale, const std::vector<int> &sizes, bool big) {
    std::printf("poly<%d>:\n", P);
    block_basic<P>(scale);
    block_inv<P>(sizes, scale);
    block_divmod<P>(scale);
    block_ln<P>(sizes, scale);
    block_exp<P>(sizes, scale);
    block_sqrt<P>(sizes, scale);
    block_pow<P>(scale);
    block_bostan<P>(scale);
    block_edges<P>();
    if (big) block_big<P>();
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    std::printf("stress_poly: poly.hpp verification (scale %d)\n", scale);

    std::vector<int> full = {1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65,
                             100, 127, 128, 129, 255, 256, 257, 500, 1000, 1024, 1025};
    if (scale > 1) full.push_back(2000);
    std::vector<int> light = {1, 2, 3, 4, 5, 7, 8, 9, 16, 17, 32, 33, 64, 65, 100, 128, 129, 257, 1000};

    run_suite<998244353>(scale, full, true);
    run_suite<167772161>(scale, light, false);

    std::printf("stress_poly: ALL OK\n");
    return 0;
}
