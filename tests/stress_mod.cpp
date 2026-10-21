// Stress test for mint.hpp — random op sequences vs an independent 128-bit reference.
// Build:  clang++ -std=c++17 -O2 -I .. stress_mod.cpp -o stress_mod
// Run:    ./stress_mod [scale]     (scale multiplies the iteration count)
#include "mint.hpp"

#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using u128 = __uint128_t;

static std::mt19937_64 RNG(20261018ULL);

static long long rnd(long long a, long long b) {
    return a + (long long)(RNG() % (unsigned long long)(b - a + 1));
}
static const char *G_block = "";
static int G_it = -1, G_op = -1, G_i = -1;
static long long G_m = -1;

static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s]: %s   (it=%d op=%d i=%d m=%lld)\n",
                 G_block, msg.c_str(), G_it, G_op, G_i, G_m);
    std::exit(1);
}
static void check(bool ok, const std::string &msg) { if (!ok) fail(msg); }

static long long norm(long long v, long long m) { return ((v % m) + m) % m; }

static long long ref_pow(long long a, long long e, long long m) {
    long long r = 1 % m;
    for (a = norm(a, m); e; e >>= 1) {
        if (e & 1) r = (long long)((u128)r * a % m);
        a = (long long)((u128)a * a % m);
    }
    return r;
}

static long long ref_inv(long long a, long long m) {
    long long g = std::gcd(a, m);
    check(g == 1, "ref_inv: not invertible");
    long long x = 0, y = 1, b = m, c = a % m;
    while (c) {
        long long t = b / c;
        long long nb = c, nc = b - t * c;
        long long ny = x - t * y;
        b = nb, c = nc, x = y, y = ny;
    }
    return norm(x, m);
}

static long long brute_inv(long long a, long long m) {
    for (long long i = 0; i < m; i++) if (a * i % m == 1) return i;
    return -1;
}

static const long long EXTREME[] = {
    0, 1, -1, 2, -2, 1000000007, 1000000008, -1000000007, -1000000008,
    2147483647, -2147483647, 2147483646, -2147483646, 3000000000LL, -3000000000LL,
    9223372036854775806LL, -9223372036854775807LL, 4611686018427387904LL, -9223372036854775807LL - 1
};

template <class Z>
static void block(long long m, int n, int ops) {
    std::vector<Z> a(n);
    std::vector<long long> r(n);

    for (int i = 0; i < n; i++) {
        long long v = (RNG() % 3 == 0) ? EXTREME[RNG() % (sizeof(EXTREME) / sizeof(long long))] : rnd(-m, m);
        a[i] = Z(v), r[i] = norm(v, m);
        check(a[i].val() == r[i], "ctor");
    }

    for (int it = 0; it < ops; it++) {
        G_it = it;
        int i = (int)(RNG() % n), j = (int)(RNG() % n);
        int op = (int)(RNG() % 9);
        G_op = op, G_i = i;
        if (RNG() % 64 == 0) i = j;
        switch (op) {
            case 0:
                a[i] += a[j], r[i] = (long long)((u128)r[i] + r[j]) % m;
                break;
            case 1:
                a[i] -= a[j], r[i] = norm(r[i] - r[j], m);
                break;
            case 2:
                a[i] *= a[j], r[i] = (long long)((u128)r[i] * r[j] % m);
                break;
            case 3: {
                long long g = std::gcd(r[j], m);
                if (g != 1) continue;
                a[i] /= a[j], r[i] = (long long)((u128)r[i] * ref_inv(r[j], m) % m);
                break;
            }
            case 4: {
                long long k = (long long)(RNG() % 70);
                a[i] = a[i].pow(k), r[i] = ref_pow(r[i], k, m);
                break;
            }
            case 5: {
                if (m == 1 || std::gcd(r[i], m) != 1) continue;
                long long o = r[i];
                a[i] = a[i].inv(), r[i] = ref_inv(o, m);
                check(a[i].val() == r[i], "inv");
                if (m <= 1000) check(a[i].val() == brute_inv(o, m), "inv vs brute force");
                check((Z(o) * a[i]).val() == 1 % m, "a * a^-1 == 1");
                break;
            }
            case 6:
                a[i] = -a[i], r[i] = norm(-r[i], m);
                break;
            case 7: {
                long long v = EXTREME[RNG() % (sizeof(EXTREME) / sizeof(long long))];
                a[i] = Z(v), r[i] = norm(v, m);
                break;
            }
            default: {
                std::ostringstream os;
                os << a[j];
                std::istringstream is(os.str());
                Z b;
                is >> b;
                check(b.val() == r[j], "io round trip");
                check((a[j] == b) && !(a[j] != b), "operator==");
                check((a[j] + Z(0)).val() == r[j], "identity");
                continue;
            }
        }
        check(a[i].val() == r[i], "op result");
        check((a[i] + a[j]).val() == (long long)((u128)r[i] + r[j]) % m, "add check");
        check((a[i] - a[j]).val() == norm(r[i] - r[j], m), "sub check");
        check((a[i] * a[j]).val() == (long long)((u128)r[i] * r[j] % m), "mul check");
        check((-a[i]).val() == norm(-r[i], m), "neg check");
    }

    for (int i = 0; i < n; i++) check(a[i].val() == r[i], "sweep");
    check(Z(1).val() == 1 % m, "one");
    check(Z(1).pow(0).val() == 1 % m, "pow 0");
    check(Z(0).pow(3).val() == 0, "pow of zero");
    check(Z(m).val() == 0 && Z(-m).val() == 0 && Z(-m - 1).val() == norm(-m - 1, m), "mod multiples");
    if (m > 1) check(Z(1).pow(-1).val() == Z(1).inv().val(), "pow(-1) == inv");
}

template <class Z>
static void inv_block(long long m, int iters) {
    if (m == 1) {
        check(Z(0).inv().val() == 0, "inv mod 1");
        check(Z(0).pow(5).val() == 0, "pow mod 1");
        return;
    }
    for (int it = 0; it < iters; it++) {
        long long v = (long long)(RNG() % (unsigned long long)m);
        if (std::gcd(v, m) != 1) continue;
        Z a(v);
        if (v) check((a * a.inv()).val() == 1 % m, "a * a^-1 == 1");
        if (m <= 1000) check(a.inv().val() == brute_inv(v, m), "inv vs brute force");
        if (v && m > 2) check((a.inv()).pow(-1).val() == a.val(), "pow(-1) == inv");
    }
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    int n = 64, ops = 4000 * scale;

    struct Blk { const char *name; int P; };
    const Blk blocks[] = {
        {"mint<1>", 1}, {"mint<2>", 2}, {"mint<3>", 3}, {"mint<7>", 7}, {"mint<12>", 12},
        {"mint<1000000006>", 1000000006}, {"mint<1000000007>", 1000000007},
        {"mint<998244353>", 998244353}, {"mint<1000000009>", 1000000009},
        {"mint<1073741789>", 1073741789}, {"mint<2147483647>", 2147483647}
    };
    for (const Blk &b : blocks) {
        G_block = b.name, G_m = b.P;
        int it = (b.P <= 12) ? ops / 8 : ops;
        if (b.P == 1) block<mint<1>>(1, n, it);
        else if (b.P == 2) block<mint<2>>(2, n, it);
        else if (b.P == 3) block<mint<3>>(3, n, it);
        else if (b.P == 7) block<mint<7>>(7, n, it);
        else if (b.P == 12) block<mint<12>>(12, n, it);
        else if (b.P == 1000000006) block<mint<1000000006>>(1000000006, n, it);
        else if (b.P == 1000000007) block<mint<1000000007>>(1000000007, n, it);
        else if (b.P == 998244353) block<mint<998244353>>(998244353, n, it);
        else if (b.P == 1000000009) block<mint<1000000009>>(1000000009, n, it);
        else if (b.P == 1073741789) block<mint<1073741789>>(1073741789, n, it);
        else block<mint<2147483647>>(2147483647, n, it);
        std::printf("  %s: OK (%d iters)\n", b.name, it);
    }

    G_block = "inv", G_m = 1000000007;
    inv_block<mint<1000000007>>(1000000007, 3000 * scale);
    inv_block<mint<998244353>>(998244353, 3000 * scale);
    inv_block<mint<1000000006>>(1000000006, 3000 * scale);
    inv_block<mint<12>>(12, 3000 * scale);
    inv_block<mint<1>>(1, 10);
    std::printf("  inv/pow blocks: OK\n");

    std::printf("mint.hpp: ALL OK\n");
    return 0;
}
