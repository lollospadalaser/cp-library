// Stress test for mat.hpp — random matrices and op sequences vs an independent reference that
// keeps plain residues and multiplies with 128-bit arithmetic.
// Build:  clang++ -std=c++17 -O2 -I .. stress_mat.cpp -o stress_mat
// Run:    ./stress_mat [scale]     (scale multiplies the iteration count)
#include "mat.hpp"

#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using u128 = __uint128_t;

static std::mt19937_64 RNG(20261019ULL);

static const char *G_block = "";
static int G_it = -1, G_op = -1;
static long long G_mod = -1;

static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s]: %s   (it=%d op=%d mod=%lld)\n", G_block, msg.c_str(), G_it, G_op, G_mod);
    std::exit(1);
}
static void check(bool ok, const std::string &msg) { if (!ok) fail(msg); }

struct Ref {
    int n;
    long long mod;
    std::vector<std::vector<long long>> a;

    Ref(int n, long long mod) : n(n), mod(mod), a(n, std::vector<long long>(n)) {}
    static Ref id(int n, long long mod) {
        Ref r(n, mod);
        for (int i = 0; i < n; i++) r.a[i][i] = 1 % mod;
        return r;
    }
    long long norm(long long v) const { return (v % mod + mod) % mod; }
    Ref mul(const Ref &o) const {
        Ref c(n, mod);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                u128 s = 0;
                for (int k = 0; k < n; k++) s = (s + u128(a[i][k]) * o.a[k][j]) % (u128)mod;
                c.a[i][j] = (long long)s;
            }
        return c;
    }
    Ref add(const Ref &o) const {
        Ref c(n, mod);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) c.a[i][j] = norm(a[i][j] + o.a[i][j]);
        return c;
    }
    Ref sub(const Ref &o) const {
        Ref c(n, mod);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) c.a[i][j] = norm(a[i][j] - o.a[i][j]);
        return c;
    }
    Ref tran() const {
        Ref c(n, mod);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) c.a[i][j] = a[j][i];
        return c;
    }
    Ref pow(long long e) const {
        Ref r = id(n, mod), b = *this;
        while (e) { if (e & 1) r = r.mul(b); b = b.mul(b), e >>= 1; }
        return r;
    }
};

template <int N, class Z>
static void compare(const mat<N, Z> &m, const Ref &r, const char *what) {
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            G_op = i * N + j;
            check(m.a[i][j].val() == r.a[i][j], what);
        }
}

template <int N, class Z>
static void compare(const mat<N, Z> &m, const mat<N, Z> &r, const char *what) {
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            G_op = i * N + j;
            check(m.a[i][j].val() == r.a[i][j].val(), what);
        }
}

template <int N, class Z>
static void block(const char *name, int ops) {
    G_block = name;
    G_mod = Z::mod();
    const long long mod = Z::mod();

    mat<N, Z> A, B;
    Ref ra(N, mod), rb(N, mod);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            long long v = (long long)(RNG() % 3 == 0 ? RNG() % 2 : RNG() % (unsigned long long)mod);
            A[i][j] = Z(v), ra.a[i][j] = v;
            long long w = (long long)(RNG() % (unsigned long long)mod);
            B[i][j] = Z(w), rb.a[i][j] = w;
        }

    for (int it = 0; it < ops; it++) {
        G_it = it;
        int op = (int)(RNG() % 6);
        switch (op) {
            case 0: A = A * B, ra = ra.mul(rb); break;
            case 1: A *= B, ra = ra.mul(rb); break;
            case 2: A = A + B, ra = ra.add(rb); break;
            case 3: A = A - B, ra = ra.sub(rb); break;
            case 4: A = A.tran(), ra = ra.tran(); break;
            default: {
                long long e = (long long)(RNG() % 40);
                A = A.pow(e), ra = ra.pow(e);
                break;
            }
        }
        compare<N, Z>(A, ra, "op result");
    }

    mat<N, Z> I = mat<N, Z>::id();
    Ref ri = Ref::id(N, mod);
    compare<N, Z>(I, ri, "id");
    compare<N, Z>(A * I, ra, "A * id");
    compare<N, Z>(I * A, ra, "id * A");
    compare<N, Z>(A.pow(0), ri, "pow 0");
    compare<N, Z>(A.pow(1), ra, "pow 1");
    compare<N, Z>(A.pow(2), ra.mul(ra), "pow 2");
    compare<N, Z>(A.pow(3), ra.mul(ra).mul(ra), "pow 3 by hand");

    long long a = 1 + (long long)(RNG() % 1000000), b = 1 + (long long)(RNG() % 1000000);
    compare<N, Z>(A.pow(a) * A.pow(b), A.pow(a + b), "pow a * pow b == pow (a+b)");
    compare<N, Z>(A.pow(2 * a), A.pow(a) * A.pow(a), "pow 2a == (pow a)^2");

    long long big = 1000000000000000000LL;
    compare<N, Z>(A.pow(big) * A.pow(big), A.pow(2 * big), "big exponent: doubling");
    compare<N, Z>(A.pow(12345), ra.pow(12345), "pow 12345 vs reference");
    compare<N, Z>(A.tran().tran(), A, "transpose twice");
    compare<N, Z>(A + B - B, A, "add then subtract");

    std::printf("  %s: OK (%d iters)\n", name, ops);
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    int base = 300;

    block<1, mint<1000000007>>("mat<1> mod 1e9+7", base * scale);
    block<2, mint<1000000007>>("mat<2> mod 1e9+7", base * scale);
    block<3, mint<1000000007>>("mat<3> mod 1e9+7", base * scale);
    block<4, mint<1000000007>>("mat<4> mod 1e9+7", base * scale / 2);
    block<5, mint<1000000007>>("mat<5> mod 1e9+7", base * scale / 2);
    block<8, mint<1000000007>>("mat<8> mod 1e9+7", base * scale / 8);
    block<2, mint<998244353>>("mat<2> mod 998244353", base * scale);
    block<3, mint<998244353>>("mat<3> mod 998244353", base * scale);
    block<4, mint<998244353>>("mat<4> mod 998244353", base * scale / 2);
    block<2, mint<12>>("mat<2> mod 12 (composite)", base * scale);
    block<3, mint<1>>("mat<3> mod 1", base * scale / 4);

    {
        G_block = "mat<3,long long>";
        G_op = -1;
        mat<3, long long> A, B;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) A[i][j] = (long long)(RNG() % 21) - 10, B[i][j] = (long long)(RNG() % 21) - 10;
        mat<3, long long> C = A * B;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) {
                long long want = 0;
                for (int k = 0; k < 3; k++) want += A[i][k] * B[k][j];
                check(C[i][j] == want, "long long element product");
            }
        check((A * mat<3, long long>::id()).a[1][2] == A.a[1][2], "long long identity");
        std::printf("  mat<3,long long>: OK (element type is generic)\n");
    }

    std::printf("mat.hpp: ALL OK\n");
    return 0;
}
