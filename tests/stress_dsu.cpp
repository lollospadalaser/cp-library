// Stress test for dsu.hpp — find/merge against a brute-force component table on random op sequences,
// plus the two shapes that break a naive implementation (long chain, repeated merges of the same pair).
// Build:  clang++ -std=c++17 -O2 -I .. stress_dsu.cpp -o stress_dsu
// Run:    ./stress_dsu [scale]
#include "dsu.hpp"

#include <cstdio>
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

// brute force: label[i] is the component of i; merging recolours the smaller-labelled side
static void bf_merge(std::vector<int> &label, int a, int b) {
    int ca = label[a], cb = label[b];
    if (ca == cb) return;
    for (auto &x : label)
        if (x == cb) x = ca;
}

int main(int argc, char **argv) {
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;

    // (1) random sequences vs the brute-force table
    for (int t = 0; t < 3000 * scale; t++) {
        int n = 1 + int(RNG() % 8), q = 1 + int(RNG() % 20);
        dsu d(n);
        std::vector<int> label(n);
        for (int i = 0; i < n; i++) label[i] = i;
        for (int k = 0; k < q; k++) {
            int a = int(RNG() % n), b = int(RNG() % n);
            d.merge(a, b);
            bf_merge(label, a, b);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    check((d.find(i) == d.find(j)) == (label[i] == label[j]),
                          "find disagrees with the brute-force table", i, j);
        }
    }
    std::printf("  random merge/find sequences vs brute force: OK\n");

    // (2) a path of n-1 merges (the shape that makes path compression matter), then every pair
    for (int n : {2, 3, 17, 1000, 20000}) {
        dsu d(n);
        for (int i = 1; i < n; i++) d.merge(i - 1, i);
        for (int i = 0; i < n; i++) check(d.find(i) == d.find(0), "path: not one component", i);
        std::printf("    path n=%d: one component\n", n);
    }

    // (3) idempotent merge and self-merge must not corrupt anything
    for (int t = 0; t < 500 * scale; t++) {
        int n = 1 + int(RNG() % 10);
        dsu d(n);
        std::vector<int> label(n);
        for (int i = 0; i < n; i++) label[i] = i;
        for (int k = 0; k < 10; k++) {
            int a = int(RNG() % n);
            d.merge(a, a);                                    // self
            bf_merge(label, a, a);
            int b = int(RNG() % n);
            d.merge(a, b), d.merge(a, b), d.merge(b, a);      // the same pair three times
            bf_merge(label, a, b);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    check((d.find(i) == d.find(j)) == (label[i] == label[j]),
                          "self/repeated merge disagrees", i, j);
        }
    }
    std::printf("  self-merge and repeated merges: OK\n");

    // (4) n = 1
    dsu one(1);
    check(one.find(0) == 0, "n=1: find");
    one.merge(0, 0);
    check(one.find(0) == 0, "n=1: self merge");
    std::printf("  n=1: OK\n");

    std::printf("%lld checks\n", CHECKS);
    std::printf("dsu.hpp: ALL OK\n");
    return 0;
}
