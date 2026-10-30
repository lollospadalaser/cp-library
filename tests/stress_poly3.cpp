// Stress test for poly3.hpp — the arbitrary-modulus polynomial operations. Verified by identity
// against naive O(n^2) arithmetic, plus a coefficient-for-coefficient differential against poly.hpp
// on a friendly prime (where both implementations are valid).
// Build:  clang++ -std=c++17 -O2 -I .. stress_poly3.cpp -o stress_poly3
// Run:    ./stress_poly3 [scale]
#include "poly3.hpp"
#include "poly_extra.hpp"
#include "poly3_extra.hpp"
#include "poly.hpp"

#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(7717);
static const char *G_what = "";
static int G_n = -1, G_m = -1;
static int G_checks = 0;

static void check(bool ok, const std::string &msg) {
    G_checks++;
    if (!ok) {
        std::fprintf(stderr, "FAIL [%s] %s (n=%d mod=%d)\n", G_what, msg.c_str(), G_n, G_m);
        std::exit(1);
    }
}

// naive truncated product, all arithmetic reduced: the reference for every identity below
static std::vector<int> nmul(const std::vector<int> &a, const std::vector<int> &b, int cap, int m) {
    std::vector<int> r(std::min<size_t>(a.size() + b.size() - 1, std::max(cap, 0)), 0);
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; j < b.size() && i + j < r.size(); j++)
            r[i + j] = p_addm(r[i + j], p_mulm(a[i], b[j], m), m);
    return r;
}

static std::vector<int> rnd(int len, int m) {
    std::vector<int> a(len);
    for (int &x : a) x = int(RNG() % m);
    return a;
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    std::vector<int> sizes = {1, 2, 3, 7, 8, 16, 63, 100, 255, 1000};

    for (int m : {1000000007, 1000000009})
        for (int sz = 0; sz < scale; sz++)
            for (int n : sizes) {
                G_m = m, G_n = n;

                // inverse: a * inv(a) == 1 mod x^n
                G_what = "p_inv";
                std::vector<int> a = rnd(1 + int(RNG() % 20), m);
                a[0] = 1 + int(RNG() % 1000);
                std::vector<int> iv = p_inv(a, n, m), pr = nmul(a, iv, n, m);
                for (size_t i = 0; i < pr.size(); i++) check(pr[i] == (i == 0 ? 1 % m : 0), "a*inv != 1");

                // divmod: b q + r == a, deg r < deg b
                G_what = "p_divmod";
                std::vector<int> b = rnd(2 + int(RNG() % 15), m);
                b.back() = 1 + int(RNG() % 1000);
                auto [q, r] = p_divmod(a, b, m);
                std::vector<int> rec = nmul(b, q, int(a.size()) + 1, m);
                rec.resize(std::max(rec.size(), a.size()), 0);
                for (size_t i = 0; i < r.size(); i++) rec[i] = p_addm(rec[i], r[i], m);
                check(r.size() < b.size(), "deg r >= deg b");
                for (size_t i = 0; i < a.size(); i++) check(rec[i] == a[i], "b*q + r != a");

                // ln: (ln a)' == a'/a
                G_what = "p_ln";
                std::vector<int> la = rnd(1 + int(RNG() % 15), m);
                la[0] = 1 % m;
                std::vector<int> l = p_ln(la, n, m), da = p_deriv(la, m);
                da.resize(n, 0);
                std::vector<int> ratio = nmul(da, p_inv(la, n, m), n > 0 ? n - 1 : 0, m);
                std::vector<int> dl = p_deriv(l, m);
                dl.resize(n > 0 ? n - 1 : 0, 0);
                check(ratio.size() == dl.size(), "ln: size");
                for (size_t i = 0; i < dl.size(); i++) check(ratio[i] == dl[i], "ln: (ln a)' != a'/a");

                // exp: ln(exp a) == a, constant term 1
                G_what = "p_exp";
                std::vector<int> ea = rnd(1 + int(RNG() % 12), m);
                ea[0] = 0;
                std::vector<int> ex = p_exp(ea, n, m), back = p_ln(ex, n, m);
                check(int(ex.size()) == n && ex[0] == 1 % m, "exp: constant term != 1");
                for (int i = 0; i < n; i++) check(back[i] == (i < int(ea.size()) ? ea[i] : 0), "exp: ln(exp a) != a");

                // sqrt: s*s == a
                G_what = "p_sqrt";
                std::vector<int> sa = rnd(1 + int(RNG() % 12), m);
                sa[0] = 1 % m;
                std::vector<int> s = p_sqrt(sa, n, m), sq = nmul(s, s, n, m);
                for (size_t i = 0; i < sq.size(); i++) check(sq[i] == (i < sa.size() ? sa[i] : 0), "sqrt: s*s != a");

                // pow against repeated squaring with naive multiplication
                G_what = "p_pow";
                std::vector<int> pa = rnd(1 + int(RNG() % 10), m);
                pa[0] = 1 % m;
                long long k = 1 + (long long)(RNG() % 150);
                std::vector<int> pw = p_pow(pa, k, n, m), ref{1 % m}, base = pa;
                base.resize(n, 0);
                for (long long e = k; e > 0; e >>= 1) {
                    if (e & 1) ref = nmul(ref, base, n, m);
                    base = nmul(base, base, n, m);
                }
                ref.resize(n, 0);
                for (int i = 0; i < n; i++) check(pw[i] == ref[i], "pow: != repeated squaring");
            }

    // differential: on a friendly prime, poly3 must agree with poly.hpp coefficient for coefficient
    {
        constexpr int M = 998244353;
        int n = 512;
        G_m = M, G_n = n;
        std::vector<int> a = rnd(30, M);
        a[0] = 5;
        poly<M> ap(30);
        for (int i = 0; i < 30; i++) ap[i] = mint<M>(a[i]);

        G_what = "differential p_inv";
        std::vector<int> iv3 = p_inv(a, n, M);
        poly<M> iv = poly_inv(ap, n);
        for (int i = 0; i < n; i++) check(iv3[i] == iv[i].val(), "p_inv vs poly_inv");

        std::vector<int> la = rnd(20, M);
        la[0] = 1;
        poly<M> lap(20);
        for (int i = 0; i < 20; i++) lap[i] = mint<M>(la[i]);
        std::vector<int> ea = la;
        ea[0] = 0;
        poly<M> eap = lap;
        eap[0] = mint<M>(0);

        G_what = "differential p_ln";
        std::vector<int> l3 = p_ln(la, n, M);
        poly<M> l = poly_ln(lap, n);
        for (int i = 0; i < n; i++) check(l3[i] == l[i].val(), "p_ln vs poly_ln");

        G_what = "differential p_exp";
        std::vector<int> e3 = p_exp(ea, n, M);
        poly<M> e = poly_exp(eap, n);
        for (int i = 0; i < n; i++) check(e3[i] == e[i].val(), "p_exp vs poly_exp");

        G_what = "differential p_sqrt";
        std::vector<int> s3 = p_sqrt(la, n, M);
        poly<M> s = poly_sqrt(lap, n);
        for (int i = 0; i < n; i++) check(s3[i] == s[i].val(), "p_sqrt vs poly_sqrt");
    }

    // bostan_mori against a direct recurrence DP, hostile modulus
    for (int t = 0; t < 20 * scale; t++) {
        int m = 1000000007, d = 2 + int(RNG() % 5);
        G_m = m, G_n = d;
        G_what = "bostan_mori";
        std::vector<int> q(d), p(int(RNG() % d));
        for (int i = 1; i < d; i++) q[i] = int(RNG() % 1000);
        q[0] = 1;
        for (int &x : p) x = int(RNG() % 1000);
        int K = 150;
        std::vector<int> f(K + 1, 0);
        int iq0 = p_invm(q[0], m);
        for (int k = 0; k <= K; k++) {
            int s = k < int(p.size()) ? p[k] : 0;
            for (int i = 1; i < d && i <= k; i++) s = p_subm(s, p_mulm(q[i], f[k - i], m), m);
            f[k] = p_mulm(s, iq0, m);
        }
        for (int k : {0, 1, 3, 20, 150}) check(bostan_mori(p, q, k, m) == f[k], "vs recurrence DP");
        (void)bostan_mori(p, q, 987654321098765LL, m);          // k up to 1e15 must not crash
    }

    // edges
    {
        G_what = "edges";
        int m = 1000000007;
        G_m = m, G_n = 1;
        std::vector<int> one{1 % m}, zero{0};
        check(p_inv(one, 1, m) == std::vector<int>{1}, "inv of [1], n=1");
        check(p_pow(one, 0, 5, m) == std::vector<int>({1, 0, 0, 0, 0}), "pow k=0");
        check(p_add(zero, zero, m) == zero, "add of zero polys");
        check(p_sub(zero, zero, m) == zero, "sub of zero polys");
        check(p_deriv(one, m).empty(), "deriv of a constant");
    }

    std::printf("  %d checks\n", G_checks);
    std::printf("poly3.hpp: ALL OK\n");
    return 0;
}
