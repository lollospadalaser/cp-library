// Stress test for xor.hpp — xor_conv against the O(nm) definition, plus the algebraic properties the
// transform relies on (inverse of the transform, distributivity, associativity, identity element).
// Build:  clang++ -std=c++17 -O2 -I .. stress_xor.cpp -o stress_xor
// Run:    ./stress_xor [scale]
#include "xor.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>

static std::mt19937_64 RNG(20261206);
static long long CHECKS = 0;

[[noreturn]] static void fail(const char *what, int a = -1, int b = -1) {
    std::printf("  FAIL [%s] a=%d b=%d\n", what, a, b);
    std::exit(1);
}
static void check(bool ok, const char *what, int a = -1, int b = -1) {
    CHECKS++;
    if (!ok) fail(what, a, b);
}

// c[k] = sum over x xor y == k of a[x]*b[y], straight from the definition.
static std::vector<long long> brute(const std::vector<long long> &a, const std::vector<long long> &b) {
    std::vector<long long> c(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; j < b.size(); j++) c[i ^ j] += a[i] * b[j];
    return c;
}

int main(int argc, char **argv) {
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;

    // (1) xor_conv vs the definition, small values so nothing overflows
    for (int t = 0; t < 4000 * scale; t++) {
        int na = 1 + int(RNG() % 9), nb = 1 + int(RNG() % 9);
        std::vector<long long> a(na), b(nb);
        for (auto &x : a) x = 1 + (long long)(RNG() % 5);
        for (auto &x : b) x = 1 + (long long)(RNG() % 5);
        std::vector<long long> got = xor_conv(a, b), want = brute(a, b);
        size_t n = 1;
        while (n < a.size() + b.size() - 1) n <<= 1;
        check(got.size() == n, "xor_conv: size is the next power of two", int(got.size()), int(n));
        for (size_t k = 0; k < want.size(); k++)
            check(got[k] == want[k], "xor_conv != definition", int(k), int(want[k] - got[k]));
        for (size_t k = want.size(); k < n; k++)
            check(got[k] == 0, "xor_conv: padding must be zero", int(k), int(got[k]));
    }
    std::printf("  xor_conv vs O(nm) definition: OK\n");

    // (2) wht is self-inverse up to the length: wht(wht(a)) == n*a
    for (int t = 0; t < 2000 * scale; t++) {
        int lg = int(RNG() % 8), n = 1 << lg;
        std::vector<long long> a(n), b;
        for (auto &x : a) x = (long long)(RNG() % 2001) - 1000;
        b = a;
        wht(b), wht(b);
        for (int i = 0; i < n; i++)
            check(b[i] == a[i] * n, "wht(wht(a)) != n*a", i, int(b[i] - a[i] * n));
        std::vector<long long> one(1, 1);
        std::vector<long long> c = xor_conv(a, one);                   // identity for xor
        check(c.size() == (size_t)n, "identity: size", int(c.size()), n);   // |a|+|e|-1 == n, already a power of two
        for (int i = 0; i < n; i++)
            check(c[i] == (i < (int)a.size() ? a[i] : 0), "a (*) e != a", i, int(c[i]));
    }
    std::printf("  wht self-inverse, identity element: OK\n");

    // (3) algebraic laws on random inputs: commutative, associative, distributive over +
    for (int t = 0; t < 500 * scale; t++) {
        int na = 1 + int(RNG() % 6), nb = 1 + int(RNG() % 6), nc = 1 + int(RNG() % 6);
        std::vector<long long> a(na), b(nb), c(nc);
        for (auto &x : a) x = (long long)(RNG() % 7) - 3;
        for (auto &x : b) x = (long long)(RNG() % 7) - 3;
        for (auto &x : c) x = (long long)(RNG() % 7) - 3;
        std::vector<long long> ab = xor_conv(a, b), ba = xor_conv(b, a);
        for (size_t i = 0; i < ab.size(); i++) check(ab[i] == ba[i], "xor_conv not commutative", int(i));
        std::vector<long long> abc1 = xor_conv(xor_conv(a, b), c), bc = xor_conv(b, c), abc2 = xor_conv(a, bc);
        size_t La = std::max(abc1.size(), abc2.size());
        abc1.resize(La, 0), abc2.resize(La, 0);
        for (size_t i = 0; i < La; i++) check(abc1[i] == abc2[i], "xor_conv not associative", int(i));
        std::vector<long long> sum(nb + nc - 1, 0);
        for (size_t i = 0; i < b.size(); i++) sum[i] = b[i];
        for (size_t i = 0; i < c.size(); i++) sum[i] += c[i];
        std::vector<long long> lhs = xor_conv(a, sum), ac = xor_conv(a, c);
        size_t L = std::max(lhs.size(), std::max(ab.size(), ac.size()));
        lhs.resize(L, 0), ab.resize(L, 0), ac.resize(L, 0);          // xor convolution is invariant
        for (size_t i = 0; i < L; i++)                              // under zero padding, so compare
            check(lhs[i] == ab[i] + ac[i], "xor_conv not distributive", int(i));   // on the padded domain
    }
    std::printf("  commutative, associative, distributive: OK\n");

    // (4) empty inputs and the single-element case
    check(xor_conv({}, {1, 2}).empty(), "empty * b must be empty");
    check(xor_conv({1, 2}, {}).empty(), "a * empty must be empty");
    std::vector<long long> s = xor_conv({3}, {5});
    check(s.size() == 1 && s[0] == 15, "1x1 convolution", int(s.size()), int(s.empty() ? -1 : s[0]));
    std::printf("  empty and 1x1: OK\n");

    // (5) the textbook use case: count pairs (i, j) whose xor is k, against a double loop
    for (int t = 0; t < 300 * scale; t++) {
        int n = 1 << (1 + int(RNG() % 5));
        std::vector<long long> a(n, 0);
        for (int i = 0; i < n; i++) a[i] = (long long)(RNG() % 4);
        std::vector<long long> got = xor_conv(a, a);
        for (int k = 0; k < n; k++) {
            long long want = 0;
            for (int i = 0; i < n; i++) want += a[i] * a[i ^ k];
            check(got[k] == want, "pair count by xor != double loop", k, int(want - got[k]));
        }
    }
    std::printf("  count pairs by xor vs double loop: OK\n");

    std::printf("%lld checks\n", CHECKS);
    std::printf("xor.hpp: ALL OK\n");
    return 0;
}
