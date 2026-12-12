// Stress test for hash.hpp — the double polynomial hash: every query is compared against an
// independent __int128 reference (it never calls mint), the substring-equality property is checked
// over every pair of ranges on small strings, and the fixed-instance build+query time is guarded.
// Build:  clang++ -std=c++17 -O2 -I .. stress_hash.cpp -o stress_hash
// Run:    ./stress_hash [scale] [dumpfile]     (a dumpfile is also readable by scripts/hash_oracle.py)
#include "hash.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>

static std::mt19937_64 RNG(20261212);
static long long CHECKS = 0;
static std::FILE *DUMP = nullptr;

[[noreturn]] static void fail(const char *what, int a = -1, int b = -1){
    std::printf("  FAIL [%s] a=%d b=%d\n", what, a, b);
    std::exit(1);
}
static void check(bool ok, const char *what, int a = -1, int b = -1){
    CHECKS++;
    if (!ok) fail(what, a, b);
}

// independent reference: plain modular arithmetic in __int128, no mint, no prefix arrays
static void ref_hash(const std::string &s, int l, int r, ull b1, ull b2, ull &x, ull &y){
    x = y = 0;
    for (int i = l; i < r; i++) {
        ull c = (unsigned char)s[i];
        x = ull((__int128)x * b1 + c) % 1000000007ull;
        y = ull((__int128)y * b2 + c) % 1000000009ull;
    }
}

static void dump(const std::string &s, int l, int r, const hashes<> &h){
    if (!DUMP) return;
    std::fprintf(DUMP, "2 %d %d %d %d %d 2 %d %d", h.b.a.val(), h.b.b.val(), (int)s.size(), l, r,
                 h.get(l, r).a.val(), h.get(l, r).b.val());
    for (unsigned char c : s) std::fprintf(DUMP, " %d", (int)c);
    std::fprintf(DUMP, "\n");
}

int main(int argc, char **argv){
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;
    if (argc > 2) DUMP = std::fopen(argv[2], "w");

    // (1) every query against the __int128 reference, and the substring property over every pair
    for (int t = 0; t < 4000 * scale; t++) {
        int n = 1 + int(RNG() % 12), alpha = 2 + int(RNG() % 3);
        std::string s(n, 'a');
        for (auto &c : s) c = char('a' + int(RNG() % alpha));
        hashes<> h(s);
        for (int l = 0; l <= n; l++)
            for (int r = l; r <= n; r++) {
                ull x, y;
                ref_hash(s, l, r, (ull)h.b.a.val(), (ull)h.b.b.val(), x, y);
                check((ull)h.get(l, r).a.val() == x && (ull)h.get(l, r).b.val() == y,
                      "query disagrees with the __int128 reference", l, r);
                dump(s, l, r, h);
                for (int l2 = 0; l2 <= n; l2++)
                    for (int r2 = l2; r2 <= n; r2++) {
                        bool same = (r - l == r2 - l2) && std::memcmp(s.data() + l, s.data() + l2, r - l) == 0;
                        check((h.get(l, r) == h.get(l2, r2)) == same, "hash/property disagreement", l, r2);
                    }
            }
    }
    std::printf("  queries vs __int128 reference + substring property: OK\n");

    // (2) all 256 byte values, one character each (the char -> code cast must not sign-extend)
    {
        std::string s;
        for (int i = 0; i < 256; i++) s += char(i);
        hashes<> h(s);
        for (int i = 0; i < 256; i++) {
            check((ull)h.get(i, i + 1).a.val() == (ull)i, "byte value is not hashed as itself", i);
            check((ull)h.get(i, i + 1).b.val() == (ull)i, "byte value is not hashed as itself", i);
        }
        std::printf("  bytes 0..255: OK\n");
    }

    // (3) empty string, empty range, whole range, the combine law, and vector<int> elements
    {
        hashes<> e("");
        check(e.get(0, 0) == hashes<>::u(0), "empty string does not hash to 0");
        std::string s = "abcabcabd";
        hashes<> h(s);
        for (int i = 0; i <= (int)s.size(); i++) check(h.get(i, i) == hashes<>::u(0), "empty range is not 0", i);
        check(h.get(0, s.size()) == h.h[s.size()], "get(0,n) is not h[n]");
        for (int m = 0; m <= (int)s.size(); m++)
            check(h.get(0, m) * h.pw[s.size() - m] + h.get(m, s.size()) == h.get(0, s.size()),
                  "hash(a)*b^(n-m)+hash(b) != hash(a+b)", m);
        vi v{0, 1, 1000000000, 999999999};
        hashes<> hv(v);
        for (int i = 0; i < (int)v.size(); i++) {
            check((ull)hv.get(i, i + 1).a.val() == (ull)v[i], "vi element is not hashed as itself", i);
            check((ull)hv.get(i, i + 1).b.val() == (ull)v[i], "vi element is not hashed as itself", i);
        }
        std::printf("  empty / combine law / vector<int>: OK\n");
    }

    // (4) the base: inside [2, P-2] and [2, Q-2], never 0 or 1, one value per process
    {
        std::string s = "hash";
        hashes<> a(s), b(s);
        int x = a.b.a.val(), y = a.b.b.val();
        check(2 <= x && x <= 1000000005, "base (a) outside [2, P-2]", x);
        check(2 <= y && y <= 1000000007, "base (b) outside [2, Q-2]", y);
        check(a.b.a == b.b.a && a.b.b == b.b.b, "two objects disagree on the base");
        check(a.get(0, 4) == b.get(0, 4), "two objects disagree on the hash");
        std::printf("  base = (%d, %d): OK\n", x, y);
    }

    // (5) hpair: literal construction, !=, reduction of values above the moduli, other modulus pairs
    {
        hashes<> h("abc");
        check(h.get(0, 3) != h.get(0, 2), "!= does not report different ranges");
        check(h.get(0, 3) == hashes<>(std::string("abc")).get(0, 3), "literal and string disagree");
        for (ull v : {(ull)9223372036854775808ull, ~0ull, (ull)1000000008, (ull)0}) {
            hashes<>::u x(v);
            check((ull)x.a.val() == v % 1000000007ull && (ull)x.b.val() == v % 1000000009ull,
                  "hpair from a 64-bit value is not reduced correctly");
        }
        hashes<998244353, 1000000007> o(std::string("abc"));
        check(2 <= o.b.a.val() && o.b.a.val() <= 998244351, "base (a) outside [2, P-2] for a custom modulus");
        check((ull)o.get(0, 1).a.val() == 'a', "custom modulus pair: single char is not its code");
        std::printf("  hpair conversions and non-default moduli: OK\n");
    }

    // (6) speed guard: one fixed instance, both phases timed once (this catches a lost power table)
#if defined(__OPTIMIZE__) && !defined(NO_SPEED_GUARD)
    {
        int n = 1000000, q = 1000000;
        std::string s(n, 'a');
        for (auto &c : s) c = char('a' + int(RNG() % 26));
        std::vector<int> ql(q), qr(q);
        for (int i = 0; i < q; i++) {
            ql[i] = int(RNG() % (n + 1));
            qr[i] = ql[i] + int(RNG() % (n - ql[i] + 1));
        }
        auto t0 = std::chrono::steady_clock::now();
        hashes<> h(s);
        auto t1 = std::chrono::steady_clock::now();
        hashes<>::u acc(0);
        for (int i = 0; i < q; i++) acc = acc + h.get(ql[i], qr[i]);
        auto t2 = std::chrono::steady_clock::now();
        double build = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double query = std::chrono::duration<double, std::milli>(t2 - t1).count();
        std::printf("  n=1e6: build %.1f ms, %d queries %.1f ms (%.1f ns each), acc=%d\n", build, q, query,
                    query * 1e6 / q, acc.a.val());
        check(build < 400 && query < 400, "build+query budget exceeded (lost power table?)");
    }
#endif

    if (DUMP) std::fclose(DUMP);
    std::printf("%lld checks\n", CHECKS);
    std::printf("hash.hpp: ALL OK\n");
    return 0;
}
