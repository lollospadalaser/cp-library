// bench_bits.cpp — bits.hpp: the bit-parallel LCS against a plain DP and against std::bitset,
// plus the per-operation cost at three sizes. Best of 3 rounds, checksums printed.
// Build: clang++ -std=c++17 -O2 -I .. bench_bits.cpp -o bench_bits
#include "bits.hpp"

#include <bitset>
#include <chrono>
#include <functional>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
static volatile long long SINK = 0;

static double ms_best3(const std::function<void()> &f) {
    double best = 1e30;
    for (int r = 0; r < 3; r++) {
        auto t0 = Clock::now();
        f();
        auto t1 = Clock::now();
        best = std::min(best, (double)std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count() / 1e6);
    }
    return best;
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

template <int N> static int lcs_bits(const std::string &A, const std::string &B) {
    Bits<N> match[26], S;
    for (int j = 0; j < (int)B.size(); j++) match[B[j] - 'a'].set(j);
    for (char c : A) {
        Bits<N> X = match[c - 'a'] | S;
        Bits<N> Y = S << 1;
        Y.set(0);
        S = X & ~(X - Y);
    }
    return S.count();
}

template <std::size_t N> static int lcs_stdbits(const std::string &A, const std::string &B) {
    std::bitset<N> match[26], S;
    for (int j = 0; j < (int)B.size(); j++) match[B[j] - 'a'].set(j);
    for (char c : A) {
        std::bitset<N> X = match[c - 'a'] | S;
        std::bitset<N> Y = S << 1;
        Y.set(0);
        std::bitset<N> D;
        unsigned borrow = 0;
        for (int j = 0; j < (int)B.size(); j++) {
            unsigned xb = X[j], yb = Y[j];
            unsigned t = xb - yb - borrow;
            borrow = (xb < yb || (borrow && xb == yb)) ? 1u : 0u;
            if (t & 1u) D.set(j);
        }
        S = X & ~D;
    }
    return (int)S.count();
}

// Addition form, operator API: needs the vector cut back to m bits after every step.
template <int N> static int lcs_add(const std::string &A, const std::string &B) {
    Bits<N> match[26], V;
    int m = (int)B.size();
    V.set();
    V.trim(m);
    for (int j = 0; j < m; j++) match[B[j] - 'a'].set(j);
    for (char c : A) {
        Bits<N> U = V & match[c - 'a'];
        V = (V + U) | (V - U);
        V.trim(m);
    }
    return m - V.count();
}

// Same four operations fused into a single pass over the words.
template <int N> static int lcs_fused(const std::string &A, const std::string &B) {
    constexpr int W = Bits<N>::W;
    using ull = unsigned long long;
    Bits<N> match[26], V;
    int m = (int)B.size();
    for (int j = 0; j < m; j++) match[B[j] - 'a'].set(j);
    V.set();
    V.trim(m);
    for (char c : A) {
        const Bits<N> &M = match[c - 'a'];
        Bits<N> R;
        ull borrow = 0, carry = 0;
        for (int i = 0; i < W; i++) {
            ull v = V.w[i], u = v & M.w[i];
            ull s = v + u, p = s + carry;
            carry = (ull)(s < v) | (ull)(p < s);
            ull d = v - u, q = d - borrow;
            borrow = (ull)(d > v) | (ull)(q > d);
            R.w[i] = p | q;
        }
        R.w[W - 1] &= Bits<N>::LAST;
        R.trim(m);
        V = R;
    }
    return m - V.count();
}

int main() {
    std::mt19937_64 RNG(20261021ULL);
    std::printf("bit-parallel LCS, alphabet 4, n = m, best of 3\n");
    std::printf("  %6s %11s %11s %11s %11s %12s\n", "n", "plain DP", "sub form", "add form", "fused loop", "std::bitset");
    for (int sz : {256, 512, 1000}) {
        std::string a(sz, 'a'), b(sz, 'a');
        for (char &c : a) c = char('a' + RNG() % 4);
        for (char &c : b) c = char('a' + RNG() % 4);
        int p = lcs_plain(a, b);
        int w = sz <= 512 ? lcs_bits<513>(a, b) : lcs_bits<1001>(a, b);
        int v = sz <= 512 ? lcs_add<513>(a, b) : lcs_add<1001>(a, b);
        int f = sz <= 512 ? lcs_fused<513>(a, b) : lcs_fused<1001>(a, b);
        int s = sz <= 512 ? lcs_stdbits<513>(a, b) : lcs_stdbits<1001>(a, b);
        double tp = ms_best3([&] { SINK = lcs_plain(a, b); });
        double tw = ms_best3([&] { SINK = sz <= 512 ? lcs_bits<513>(a, b) : lcs_bits<1001>(a, b); });
        double tv = ms_best3([&] { SINK = sz <= 512 ? lcs_add<513>(a, b) : lcs_add<1001>(a, b); });
        double tf = ms_best3([&] { SINK = sz <= 512 ? lcs_fused<513>(a, b) : lcs_fused<1001>(a, b); });
        double ts = ms_best3([&] { SINK = sz <= 512 ? lcs_stdbits<513>(a, b) : lcs_stdbits<1001>(a, b); });
        std::printf("  %6d %9.3fms %9.3fms %9.3fms %9.3fms %10.3fms  %4.0fx/%4.0fx/%4.0fx  lens %d/%d/%d/%d/%d %s\n",
                    sz, tp, tw, tv, tf, ts, tp / tw, tp / tv, tp / tf, p, w, v, f, s,
                    (p == w && w == v && v == f && f == s) ? "" : "MISMATCH");
    }

    std::printf("\nbit-parallel LCS at a size where the DP cannot run\n");
    {
        int sz = 100000;
        std::string a(sz, 'a'), b(sz, 'a');
        for (char &c : a) c = char('a' + RNG() % 4);
        for (char &c : b) c = char('a' + RNG() % 4);
        int w = lcs_bits<100001>(a, b), v = lcs_add<100001>(a, b), f = lcs_fused<100001>(a, b);
        double tw = ms_best3([&] { SINK = lcs_bits<100001>(a, b); });
        double tv = ms_best3([&] { SINK = lcs_add<100001>(a, b); });
        double tf = ms_best3([&] { SINK = lcs_fused<100001>(a, b); });
        std::printf("  n = m = %d, length %d (%s)\n", sz, w, (w == v && v == f) ? "all three agree" : "MISMATCH");
        std::printf("    sub form (operator API)   %8.1f ms  (%5.0f ns/char)\n", tw, tw * 1e6 / sz);
        std::printf("    add form (operator API)   %8.1f ms  (%5.0f ns/char)\n", tv, tv * 1e6 / sz);
        std::printf("    fused word loop           %8.1f ms  (%5.0f ns/char)  %.2fx the sub form\n", tf, tf * 1e6 / sz, tw / tf);
        double ts = ms_best3([&] { SINK = lcs_stdbits<100001>(a, b); });
        std::printf("    std::bitset<100001>       %8.1f ms  (%5.0f ns/char)  %.0fx the fused loop\n", ts, ts * 1e6 / sz, ts / tf);
    }

    std::printf("\nper-operation cost of Bits<N> (operands vary per iteration so nothing is hoisted)\n");
    for (int nbits : {100000, 1000000}) {
        if (nbits == 100000) {
            const int R = 2000;
            static Bits<100000> A[8], B[8];
            for (int k = 0; k < 8; k++)
                for (int i = 0; i < 100000; i++) {
                    if (RNG() % 3 == 0) A[k].set(i);
                    if (RNG() % 5 == 0) B[k].set(i);
                }
            auto per = [&](auto f) { return ms_best3([&] { for (int r = 0; r < R; r++) f(r); }) * 1e6 / R; };
            std::printf("  N=100000  and %5.1f  or %5.1f  xor %5.1f  not %5.1f  shl1 %5.1f  sub %5.1f  count %5.1f ns\n",
                        per([&](int r) { SINK = (A[r & 7] & B[r & 7]).count(); }),
                        per([&](int r) { SINK = (A[r & 7] | B[r & 7]).count(); }),
                        per([&](int r) { SINK = (A[r & 7] ^ B[r & 7]).count(); }),
                        per([&](int r) { SINK = (~A[r & 7]).count(); }),
                        per([&](int r) { SINK = (A[r & 7] << 1).count(); }),
                        per([&](int r) { SINK = (A[r & 7] - B[r & 7]).count(); }),
                        per([&](int r) { SINK = A[r & 7].count(); }));
        } else {
            const int R = 200;
            static Bits<1000000> A[4], B[4];
            for (int k = 0; k < 4; k++)
                for (int i = 0; i < 1000000; i++) {
                    if (RNG() % 3 == 0) A[k].set(i);
                    if (RNG() % 5 == 0) B[k].set(i);
                }
            auto per = [&](auto f) { return ms_best3([&] { for (int r = 0; r < R; r++) f(r); }) * 1e6 / R; };
            std::printf("  N=1e6     and %5.1f  or %5.1f  xor %5.1f  not %5.1f  shl1 %5.1f  sub %5.1f  count %5.1f ns\n",
                        per([&](int r) { SINK = (A[r & 3] & B[r & 3]).count(); }),
                        per([&](int r) { SINK = (A[r & 3] | B[r & 3]).count(); }),
                        per([&](int r) { SINK = (A[r & 3] ^ B[r & 3]).count(); }),
                        per([&](int r) { SINK = (~A[r & 3]).count(); }),
                        per([&](int r) { SINK = (A[r & 3] << 1).count(); }),
                        per([&](int r) { SINK = (A[r & 3] - B[r & 3]).count(); }),
                        per([&](int r) { SINK = A[r & 3].count(); }));
        }
    }

    std::printf("\nchecksum %lld\n", (long long)SINK);
    return 0;
}
