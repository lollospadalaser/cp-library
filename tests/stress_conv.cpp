// Stress test for conv.hpp / conv3.hpp — every path against a naive O(nm) convolution computed in
// __int128, at every size where the power-of-two logic can go wrong, plus modular, arbitrary-modulus,
// exact-integer and big-integer checks.
// Build:  clang++ -std=c++17 -O2 -I .. stress_conv.cpp -o stress_conv
// Run:    ./stress_conv [scale]
#ifdef CONV_FAST
#include "conv_fast.hpp"       // must come first: conv3.hpp includes conv.hpp only if no core is loaded
#endif
#include "conv3.hpp"

#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(20261028ULL);
static const char *G_what = "";
static int G_n = -1, G_m = -1;

[[noreturn]] static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s]: %s  (n=%d m=%d)\n", G_what, msg.c_str(), G_n, G_m);
    std::exit(1);
}
static void check(bool ok, const std::string &msg) { if (!ok) fail(msg); }

// exact reference, no modulus
static std::vector<__int128> naive_ll(const std::vector<long long> &a, const std::vector<long long> &b) {
    std::vector<__int128> c(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; j < b.size(); j++) c[i + j] += (__int128)a[i] * b[j];
    return c;
}

static void block_friendly(int mod, int scale) {
    G_what = mod == 998244353 ? "conv/998244353" : "conv/other-prime";
    std::vector<int> sizes = {1, 2, 3, 4, 5, 7, 60, 61, 62, 63, 64, 65, 66, 127, 128, 129, 130, 255, 256, 257, 512, 1000};
    for (int n : sizes) {
        for (int rep = 0; rep < scale; rep++) {
            int m = 1 + int(RNG() % 300);
            G_n = n, G_m = m;
            std::vector<int> a(n), b(m);
            for (int &x : a) x = int(RNG() % mod);
            for (int &x : b) x = int(RNG() % mod);
            auto c = conv(a, b, mod);
            check(int(c.size()) == n + m - 1, "result size");
            std::vector<__int128> ref = naive_ll(std::vector<long long>(a.begin(), a.end()),
                                                std::vector<long long>(b.begin(), b.end()));
            for (int i = 0; i < n + m - 1; i++) {
                long long want = (long long)(ref[i] % mod);
                if (want != c[i]) fail("value at " + std::to_string(i) + ": got " + std::to_string(c[i]) +
                                       " want " + std::to_string(want));
            }
        }
    }
    std::printf("  mod %d: OK\n", mod);
}

static void block_mint(int scale) {
    G_what = "conv/mint";
    using Z = mint<998244353>;
    for (int rep = 0; rep < scale * 5; rep++) {
        int n = 1 + int(RNG() % 200), m = 1 + int(RNG() % 200);
        G_n = n, G_m = m;
        std::vector<Z> a(n), b(m);
        for (auto &x : a) x = Z((long long)(RNG() % 998244353));
        for (auto &x : b) x = Z((long long)(RNG() % 998244353));
        auto c = conv(a, b);
        check(int(c.size()) == n + m - 1, "mint result size");
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) c[i + j] -= a[i] * b[j];
        for (int i = 0; i < n + m - 1; i++) if (c[i].val() != 0) fail("mint leftover at " + std::to_string(i));
    }
    std::printf("  mint<998244353>: OK\n");
}

static void block_arb(int scale) {
    G_what = "conv_arb";
    for (int mod : {1000000007, 1000000009, 998244353, 1004535809, 469762049}) {
        for (int rep = 0; rep < scale * 3; rep++) {
            int n = 1 + int(RNG() % 150), m = 1 + int(RNG() % 150);
            G_n = n, G_m = m;
            std::vector<int> a(n), b(m);
            for (int &x : a) x = int(RNG() % (2 * (long long)mod)) - mod;      // negatives included
            for (int &x : b) x = int(RNG() % (2 * (long long)mod)) - mod;
            auto c = conv_arb(a, b, mod);
            check(int(c.size()) == n + m - 1, "arb result size");
            std::vector<__int128> ref = naive_ll(std::vector<long long>(a.begin(), a.end()),
                                                std::vector<long long>(b.begin(), b.end()));
            for (int i = 0; i < n + m - 1; i++) {
                long long want = (long long)(((ref[i] % mod) + mod) % mod);
                if (want != c[i]) fail("mod " + std::to_string(mod) + " at " + std::to_string(i) + ": got " +
                                       std::to_string(c[i]) + " want " + std::to_string(want));
            }
        }
    }
    std::printf("  conv_arb (1e9+7, 1e9+9, three friendly primes, negatives): OK\n");
}

static void block_ll(int scale) {
    G_what = "conv_ll";
    for (int rep = 0; rep < scale * 3; rep++) {
        int n = 1 + int(RNG() % 150), m = 1 + int(RNG() % 150);
        G_n = n, G_m = m;
        std::vector<long long> a(n), b(m);
        for (long long &x : a) x = (long long)(RNG() % 200000001) - 100000000;   // keeps n*A*B inside ll
        for (long long &x : b) x = (long long)(RNG() % 200000001) - 100000000;
        auto c = conv_ll(a, b);
        std::vector<__int128> ref = naive_ll(a, b);
        for (int i = 0; i < n + m - 1; i++)
            if ((__int128)c[i] != ref[i]) fail("exact at " + std::to_string(i));
    }
    std::printf("  conv_ll (exact, negatives, coefficients up to 1e8): OK\n");
}

static void block_edges() {
    G_what = "edges";
    // empty
    check(conv(std::vector<int>{}, std::vector<int>{1, 2}, 998244353).empty(), "empty a");
    check(conv(std::vector<int>{1, 2}, std::vector<int>{}, 998244353).empty(), "empty b");
    check(conv_arb(std::vector<int>{}, std::vector<int>{1}, 1000000007).empty(), "conv_arb empty");
    check(conv_ll(std::vector<long long>{}, std::vector<long long>{1}).empty(), "conv_ll empty");
    // one element each
    check(conv(std::vector<int>{7}, std::vector<int>{9}, 998244353) == std::vector<int>{63}, "1x1");
    check(conv_arb(std::vector<int>{1000000006}, std::vector<int>{1000000006}, 1000000007) == std::vector<int>{1}, "(m-1)^2 = 1");
    check(conv_ll(std::vector<long long>{-3}, std::vector<long long>{4}) == std::vector<long long>{-12}, "-3*4");
    // all zeros, all ones
    std::vector<int> z(100, 0), o(100, 1);
    auto cz = conv(z, o, 998244353);
    for (int x : cz) check(x == 0, "zeros stay zero");
    auto co = conv(o, o, 998244353);
    for (int i = 0; i < 199; i++) check(co[i] == std::min(i, 198 - i) + 1, "ones triangle");
    // aliasing: a and b are the same object
    std::vector<int> s(500);
    for (int &x : s) x = int(RNG() % 998244353);
    auto cs = conv(s, s, 998244353);
    std::vector<__int128> ref = naive_ll(std::vector<long long>(s.begin(), s.end()),
                                        std::vector<long long>(s.begin(), s.end()));
    for (int i = 0; i < 999; i++) check((long long)(ref[i] % 998244353) == cs[i], "self-convolution");
    std::printf("  edges (empty, 1x1, zeros, ones, self-convolution): OK\n");
}

// The classic use: multiply two big integers given as digit strings.
static void block_bigint(int scale) {
    G_what = "bigint";
    for (int rep = 0; rep < scale * 2; rep++) {
        int la = 1 + int(RNG() % 400), lb = 1 + int(RNG() % 400);
        G_n = la, G_m = lb;
        std::string A(la, '0'), B(lb, '0');
        for (char &c : A) c = char('0' + RNG() % 10);
        for (char &c : B) c = char('0' + RNG() % 10);
        A[0] = char('1' + RNG() % 9), B[0] = char('1' + RNG() % 9);         // no leading zeros
        std::vector<long long> a, b;
        for (auto it = A.rbegin(); it != A.rend(); ++it) a.push_back(*it - '0');
        for (auto it = B.rbegin(); it != B.rend(); ++it) b.push_back(*it - '0');
        auto c = conv_ll(a, b);
        // carry-propagate to digits, compare with the schoolbook product string
        std::string got;
        long long carry = 0;
        for (size_t i = 0; i < c.size(); i++) {
            long long v = c[i] + carry;
            got.push_back(char('0' + v % 10));
            carry = v / 10;
        }
        while (carry) { got.push_back(char('0' + carry % 10)); carry /= 10; }
        while (got.size() > 1 && got.back() == '0') got.pop_back();
        std::string want;
        {
            std::vector<int> d(la + lb, 0);
            for (int i = 0; i < la; i++)
                for (int j = 0; j < lb; j++) d[i + j] += (A[la - 1 - i] - '0') * (B[lb - 1 - j] - '0');
            int car = 0;
            for (size_t i = 0; i < d.size(); i++) { int v = d[i] + car; want.push_back(char('0' + v % 10)); car = v / 10; }
            while (car) { want.push_back(char('0' + car % 10)); car /= 10; }
            while (want.size() > 1 && want.back() == '0') want.pop_back();
        }
        check(got == want, "big integer product (" + std::to_string(la) + " x " + std::to_string(lb) + " digits)");
    }
    std::printf("  big integer multiplication via conv_ll: OK\n");
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    block_friendly(998244353, scale);
    block_friendly(167772161, scale);
    block_friendly(469762049, scale);
    block_friendly(1004535809, scale);
    block_friendly(754974721, scale);
    block_mint(scale);
    block_arb(scale);
    block_ll(scale);
    block_edges();
    block_bigint(scale);
    #ifdef CONV_FAST
    std::printf("conv_fast.hpp / conv3.hpp: ALL OK\n");
#else
    std::printf("conv.hpp / conv3.hpp: ALL OK\n");
#endif
    return 0;
}
