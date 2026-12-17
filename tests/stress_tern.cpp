// Stress test for tern.hpp — integer ternary search on convex sequences against a brute-force scan,
// plus the boundary shapes (single point, constant, plateau minimum, monotone, huge ranges) and an
// evaluation-count guard.
// Build:  clang++ -std=c++17 -O2 -I .. stress_tern.cpp -o stress_tern
// Run:    ./stress_tern [scale]
#include "tern.hpp"

#include <cstdio>
#include <random>

static std::mt19937_64 RNG(20261217);
static long long CHECKS = 0;

[[noreturn]] static void fail(const char *what, long long a = -1, long long b = -1){
    std::printf("  FAIL [%s] a=%lld b=%lld\n", what, a, b);
    std::exit(1);
}
static void check(bool ok, const char *what, long long a = -1, long long b = -1){
    CHECKS++;
    if (!ok) fail(what, a, b);
}

// a random convex sequence: non-decreasing differences, values possibly negative and large
static std::vector<long long> random_convex(int n, long long diff_range, long long start){
    std::vector<long long> d(n > 0 ? n - 1 : 0);
    for (auto &x : d) x = (long long)(RNG() % (2 * diff_range + 1)) - diff_range;
    std::sort(d.begin(), d.end());
    std::vector<long long> f(n);
    f[0] = start;
    for (int i = 0; i + 1 < n; i++) f[i + 1] = f[i] + d[i];
    return f;
}

int main(int argc, char **argv){
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;

    // (1) random convex sequences, random sub-interval, negative or positive coordinates
    for (int t = 0; t < 4000 * scale; t++){
        int n = 1 + int(RNG() % 60);
        long long dr = (long long)(RNG() % 3) == 0 ? 1000000000000LL : 1000;
        long long start = (long long)(RNG() % 2000000000000001ULL) - 1000000000000000LL;
        auto f = random_convex(n, dr, start);
        int li = int(RNG() % n), ri = int(RNG() % n);
        if (li > ri) std::swap(li, ri);
        // the queried coordinates are li..ri shifted by an arbitrary offset (can be negative)
        long long off = (long long)(RNG() % 2000001) - 1000000;
        long long l = li + off, r = ri + off;
        auto g = [&](long long i) { return f[(int)(i - off)]; };
        long long x = tern(l, r, g);
        check(x >= l && x <= r, "argmin outside [l, r]", x, l);
        long long best = g(l);
        for (long long i = l; i <= r; i++) best = std::min(best, g(i));
        check(g(x) == best, "tern value != brute minimum", g(x), best);
    }
    std::printf("  random convex sequences vs brute force: OK\n");

    // (2) known shapes
    {
        auto id = [](long long i) { return i; };
        check(tern(7LL, 7LL, id) == 7, "single point");
        check(tern(-5LL, -5LL, id) == -5, "single negative point");
        auto c = [](long long) { return 42LL; };
        for (long long l = -3; l <= 3; l++)
            for (long long r = l; r <= l + 10; r++){
                long long x = tern(l, r, c);
                check(x >= l && x <= r && c(x) == 42, "constant sequence", x, l);
            }
        // convex with a 2-point and a 5-point minimum plateau, checked from both sides
        for (int pw = 2; pw <= 5; pw++){
            // f(i) = max(0, i-0, 0) shape: plateau of pw points at 0 starting at 10
            auto p = [&](long long i) {
                if (i < 10) return 10 - i;
                if (i < 10 + pw) return 0LL;
                return i - (10 + pw) + 1;
            };
            for (long long l = 0; l <= 20; l++)
                for (long long r = l; r <= 25; r++){
                    long long x = tern(l, r, p);
                    long long best = p(l);
                    for (long long i = l; i <= r; i++) best = std::min(best, p(i));
                    check(x >= l && x <= r && p(x) == best, "plateau minimum", x, l);
                }
        }
        auto inc = [](long long i) { return 3 * i - 11; };
        auto dec = [](long long i) { return -3 * i + 11; };
        check(tern(-1000000000000LL, 1000000000000LL, inc) == -1000000000000LL, "monotone inc");
        check(tern(-1000000000000LL, 1000000000000LL, dec) == 1000000000000LL, "monotone dec");
    }
    std::printf("  boundary shapes: OK\n");

    // (3) evaluation count on a 1e9-wide interval: 2 per ternary step + at most 3 in the scan
    {
        long long calls = 0;
        auto f = [&](long long i) { calls++; return (i - 400000000LL) * (i - 400000000LL); };
        long long x = tern(0LL, 1000000000LL, f);
        check(x == 400000000LL, "quadratic argmin", x);
        check(calls <= 200, "too many evaluations", calls);
        std::printf("    calls on [0, 1e9]: %lld\n", calls);
    }

    std::printf("%lld checks\n", CHECKS);
    std::printf("tern.hpp: ALL OK\n");
    return 0;
}
