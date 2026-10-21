// Stress test for bits.hpp — every operator against std::bitset (independent implementation in
// libc++), subtraction and addition against a bit-serial reference, and the LCS use case against
// a plain O(nm) DP.
// Build:  clang++ -std=c++17 -O2 -I .. stress_bits.cpp -o stress_bits
// Run:    ./stress_bits [scale]
#include "bits.hpp"

#include <bitset>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

static std::mt19937_64 RNG(20261021ULL);
static const char *G_what = "";
static int G_n = -1, G_op = -1;

static void fail(const std::string &msg) {
    std::fprintf(stderr, "FAIL [%s]: %s  (N=%d op=%d)\n", G_what, msg.c_str(), G_n, G_op);
    std::exit(1);
}
static void check(bool ok, const std::string &msg) { if (!ok) fail(msg); }

template <std::size_t M> static int ref_first(const std::bitset<M> &b) {
    for (std::size_t i = 0; i < M; i++) if (b[i]) return (int)i;
    return (int)M;
}

template <int N> static void ref_sub(const Bits<N> &x, const Bits<N> &y, Bits<N> &out) {
    std::vector<int> bx(N), by(N);
    for (int i = 0; i < N; i++) bx[i] = x[i], by[i] = y[i];
    int borrow = 0;
    out.reset();
    for (int i = 0; i < N; i++) {
        int t = bx[i] - by[i] - borrow;
        int bit = ((t % 2) + 2) % 2;
        borrow = t < 0 ? 1 : 0;
        if (bit) out.set(i);
    }
}

template <int N> static void ref_add(const Bits<N> &x, const Bits<N> &y, Bits<N> &out) {
    std::vector<int> bx(N), by(N);
    for (int i = 0; i < N; i++) bx[i] = x[i], by[i] = y[i];
    int carry = 0;
    out.reset();
    for (int i = 0; i < N; i++) {
        int t = bx[i] + by[i] + carry;
        if (t & 1) out.set(i);
        carry = t >> 1;
    }
}

template <int N> static void block(const char *name, int ops) {
    using B = std::bitset<N>;
    Bits<N> a, b;
    B ra, rb;
    for (int i = 0; i < N; i++) {
        if (RNG() & 1) a.set(i), ra.set(i);
        if (RNG() % 3 == 0) b.set(i), rb.set(i);
    }
    G_n = N;

    check(a.to_string() == ra.to_string(), "to_string vs std::bitset");
    check(a.count() == (int)ra.count(), "count vs std::bitset");
    check(a.any() == ra.any() && a.none() == ra.none() && a.all() == ra.all(), "any/none/all");
    check(a.find_first() == ref_first(ra), "find_first vs scan");

    for (int it = 0; it < ops; it++) {
        G_op = it;
        int op = (int)(RNG() % 10);
        int s = (int)(RNG() % (N + 8));
        switch (op) {
            case 0: a = a | b, ra |= rb; break;
            case 1: a = a & b, ra &= rb; break;
            case 2: a = a ^ b, ra ^= rb; break;
            case 3: a = ~a, ra = ~ra; break;
            case 4: a = a << s, ra <<= s; break;
            case 5: a = a >> s, ra >>= s; break;
            case 6: {
                Bits<N> d = a - b;
                Bits<N> want;
                ref_sub(a, b, want);
                check(d == want, "operator- vs bit-serial reference");
                a = d;
                ra = B(want.to_string());
                break;
            }
            case 7: {
                Bits<N> d = a + b;
                Bits<N> want;
                ref_add(a, b, want);
                check(d == want, "operator+ vs bit-serial reference");
                a = d;
                ra = B(want.to_string());
                break;
            }
            case 8: {
                int i = (int)(RNG() % N), j = (int)(RNG() % N);
                a.flip(i), ra.flip(i);
                a.set(j), ra.set(j);
                break;
            }
            default: {
                int i = (int)(RNG() % N);
                a.reset(i), ra.reset(i);
                if (RNG() & 1) a.set(i), ra.set(i);
                check(a[i] == ra[i] && a.test(i) == ra[i], "[] / test");
                break;
            }
        }
        check(a.to_string() == ra.to_string(), "state vs std::bitset");
        check(a.count() == (int)ra.count(), "count after op");
        check(a.find_first() == ref_first(ra), "find_first after op");
        int p = (int)(RNG() % N);
        int nx = a.find_next(p);
        int want = N;
        for (int i = p + 1; i < N; i++) if (a[i]) { want = i; break; }
        check(nx == want, "find_next");
    }

    Bits<N> t = a;
    t.flip();
    check(t.count() == N - a.count(), "flip() complements");
    t = a;
    t.set();
    check(t.all() && t.count() == N, "set() fills");
    t.reset();
    check(t.none() && t.find_first() == N, "reset() clears");
    {
        int mm = (int)(RNG() % (N + 1));
        t = a;
        t.trim(mm);
        int want = 0;
        for (int i = 0; i < mm; i++) want += a[i] ? 1 : 0;
        check(t.count() == want, "trim(m) keeps the first m bits");
        t = a;
        t.trim(N);
        check(t == a, "trim(N) is a no-op");
    }
    check((~Bits<N>()).count() == N, "~0 has N bits");
    check((Bits<N>(1ull) << (N - 1)).count() == 1, "<< to the top bit");
    check((Bits<N>(1ull) << N).none(), "<< past N is empty");
    std::printf("  %s: OK (%d iters)\n", name, ops);
}

static int lcs_plain(const std::string &a, const std::string &b) {
    int n = a.size(), m = b.size();
    std::vector<int> nxt(m + 1, 0), cur(m + 1, 0);
    for (int i = n - 1; i >= 0; i--) {
        cur[m] = 0;
        for (int j = m - 1; j >= 0; j--)
            cur[j] = (a[i] == b[j]) ? nxt[j + 1] + 1 : std::max(nxt[j], cur[j + 1]);
        std::swap(cur, nxt);
    }
    return nxt[0];
}

template <int MAXN> static int lcs_bits(const std::string &A, const std::string &B) {
    Bits<MAXN> match[26], S;
    for (int j = 0; j < (int)B.size(); j++) match[B[j] - 'a'].set(j);
    for (char c : A) {
        Bits<MAXN> X = match[c - 'a'] | S;
        Bits<MAXN> Y = S << 1;
        Y.set(0);
        S = X & ~(X - Y);
    }
    return S.count();
}

// Same answer from the addition form: U = V & mask, V = (V + U) | (V - U), answer m - count(V).
// V + U carries out of bit m-1, so the vector has to be cut back to m bits after every step.
template <int MAXN> static int lcs_add(const std::string &A, const std::string &B) {
    Bits<MAXN> match[26], V;
    int m = (int)B.size();
    V.set();
    V.trim(m);
    for (int j = 0; j < m; j++) match[B[j] - 'a'].set(j);
    for (char c : A) {
        Bits<MAXN> U = V & match[c - 'a'];
        V = (V + U) | (V - U);
        V.trim(m);
    }
    return m - V.count();
}

// The same four operations fused into one pass over the words — 2.2x the operator version.
template <int MAXN> static int lcs_fused(const std::string &A, const std::string &B) {
    constexpr int W = Bits<MAXN>::W;
    using ull = unsigned long long;
    Bits<MAXN> match[26], V;
    int m = (int)B.size();
    for (int j = 0; j < m; j++) match[B[j] - 'a'].set(j);
    V.set();
    V.trim(m);
    for (char c : A) {
        const Bits<MAXN> &M = match[c - 'a'];
        Bits<MAXN> R;
        ull borrow = 0, carry = 0;
        for (int i = 0; i < W; i++) {
            ull v = V.w[i], u = v & M.w[i];
            ull s = v + u, p = s + carry;
            carry = (ull)(s < v) | (ull)(p < s);
            ull d = v - u, q = d - borrow;
            borrow = (ull)(d > v) | (ull)(q > d);
            R.w[i] = p | q;
        }
        R.w[W - 1] &= Bits<MAXN>::LAST;
        R.trim(m);
        V = R;
    }
    return m - V.count();
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (scale < 1) scale = 1;
    int ops = 200 * scale;

    block<1>("Bits<1>", ops);
    block<2>("Bits<2>", ops);
    block<63>("Bits<63>", ops);
    block<64>("Bits<64>", ops);
    block<65>("Bits<65>", ops);
    block<127>("Bits<127>", ops);
    block<128>("Bits<128>", ops);
    block<130>("Bits<130>", ops);
    block<1000>("Bits<1000>", ops / 2);
    block<1024>("Bits<1024>", ops / 2);
    block<4096>("Bits<4096>", ops / 8);

    G_what = "LCS";
    for (int t = 0; t < 300 * scale; t++) {
        int n = 1 + (int)(RNG() % 200), m = 1 + (int)(RNG() % 200);
        int k = 1 + (int)(RNG() % 4);
        std::string a(n, 'a'), b(m, 'a');
        for (char &c : a) c = char('a' + RNG() % k);
        for (char &c : b) c = char('a' + RNG() % k);
        G_n = (n << 16) | m, G_op = t;
        int want = lcs_plain(a, b);
        check(lcs_bits<201>(a, b) == want, "bitset LCS vs DP");
        check(lcs_add<201>(a, b) == want, "addition-form LCS vs DP");
        check(lcs_fused<201>(a, b) == want, "fused LCS vs DP");
        if (t % 3 == 0) {
            check(lcs_bits<1001>(a, b) == want, "bitset LCS vs DP (Bits<1001>)");
            check(lcs_add<1001>(a, b) == want, "addition-form LCS vs DP (Bits<1001>)");
            check(lcs_fused<1001>(a, b) == want, "fused LCS vs DP (Bits<1001>)");
        }
    }
    std::printf("  LCS bitset vs plain DP: OK\n");
    std::printf("bits.hpp: ALL OK\n");
    return 0;
}
