// Stress test for spar.hpp — sparse-table min queries against a brute-force scan, for int and
// long long, with duplicates, extreme values and n = 1.
// Build:  clang++ -std=c++17 -O2 -I .. stress_spar.cpp -o stress_spar
// Run:    ./stress_spar [scale]
#include "spar.hpp"

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static std::mt19937_64 RNG(20261226);
static long long CHECKS = 0;

[[noreturn]] static void fail(const char *what, int a = -1, int b = -1){
    std::printf("  FAIL [%s] a=%d b=%d\n", what, a, b);
    std::exit(1);
}
static void check(bool ok, const char *what, int a = -1, int b = -1){
    CHECKS++;
    if (!ok) fail(what, a, b);
}

template<class T>
static void check_range(const std::vector<T> &a, int l, int r){
    T best = a[l];
    for (int i = l + 1; i < r; i++) best = std::min(best, a[i]);
    spar<T> s(a);
    check(s.prod(l, r) == best, "prod != brute min", l, r);
}

template<class T>
static void run_random(long long iters){
    for (long long it = 0; it < iters; it++){
        int n = 1 + int(RNG() % 80);
        std::vector<T> a(n);
        for (auto &x : a){
            switch (RNG() % 4){
                case 0: x = T(RNG() % 5); break;
                case 1: x = T((long long)(RNG() % 2000000001ULL) - 1000000000LL); break;
                case 2: x = T(RNG() % 1000); break;
                default:
                    if constexpr (sizeof(T) > 4)
                        x = T((long long)(RNG() % 1000000000000000000ULL) - 500000000000000000LL);
                    else
                        x = T((long long)(RNG() % 2000000001ULL) - 1000000000LL);
            }
        }
        spar<T> s(a);
        for (int q = 0; q < 40; q++){
            int l = int(RNG() % n), r = int(RNG() % n) + 1;
            if (l > r) std::swap(l, r);
            if (l == r) continue;
            T best = a[l];
            for (int i = l + 1; i < r; i++) best = std::min(best, a[i]);
            check(s.prod(l, r) == best, "prod != brute min", l, r);
        }
        check(s.prod(0, n) == *std::min_element(a.begin(), a.end()), "whole array", 0, n);
        check(s.prod(n - 1, n) == a[n - 1], "last single", n - 1, n);
    }
}

int main(int argc, char **argv){
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    run_random<int>(3000LL * scale);
    run_random<long long>(1500LL * scale);
    std::printf("  random int/long long vs brute force: OK\n");

    // extremes and tiny sizes
    {
        std::vector<int> a = {INT_MAX, INT_MIN, 0, INT_MIN, INT_MAX, 1};
        for (int l = 0; l < (int)a.size(); l++)
            for (int r = l + 1; r <= (int)a.size(); r++)
                check_range(a, l, r);
        std::vector<long long> b = {LLONG_MAX, LLONG_MIN, 0, LLONG_MIN, LLONG_MAX, 1};
        for (int l = 0; l < (int)b.size(); l++)
            for (int r = l + 1; r <= (int)b.size(); r++)
                check_range(b, l, r);
        std::vector<int> one = {42};
        check_range(one, 0, 1);
    }
    std::printf("  extremes, tiny sizes: OK\n");
    std::printf("OK %lld checks\n", CHECKS);
    return 0;
}
