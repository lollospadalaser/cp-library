#pragma once
// bits.hpp — contest edition. Bits<N> is a fixed-size bit vector of N bits, stored in 64-bit words.
//   Pick N where you write it; for a size that comes from the input use Bits<MAX> and touch only the
//   first m bits. Every bitwise operator works on all words, so cost is O(N/64) per operation.
//   e.g.  Bits<1001> S;  S.set(3);  S |= M;  S = X & ~(X - (S << 1 | Bits<1001>(1)));  S.count();
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include <cassert>
#include <cstdlib>
#include <string>
using namespace std;

template <int N>
struct Bits {
    static_assert(N >= 1, "Bits<N>: N must be at least 1");
    static constexpr int W = (N + 63) / 64;
    static constexpr unsigned long long LAST = ~0ull >> ((64 - (N - 1) % 64 - 1) & 63);   // valid bits in word W-1
    using ull = unsigned long long;

    unsigned long long w[W]{};

    Bits() = default;
    Bits(unsigned long long v) { w[0] = v & LAST; }
    explicit Bits(const string &s) {                                                     // optional
        for (int i = 0; i < (int)s.size() && i < N; i++) if (s[s.size() - 1 - i] == '1') set(i);
    }

    static void chk(int i) { assert(0 <= i && i < N); if (unsigned(i) >= unsigned(N)) abort(); }

    bool operator[](int i) const { chk(i); return (w[i >> 6] >> (i & 63)) & 1ull; }         // optional
    bool test(int i) const { chk(i); return (w[i >> 6] >> (i & 63)) & 1ull; }
    void set(int i) { chk(i); w[i >> 6] |= 1ull << (i & 63); }
    void set() { for (int i = 0; i < W; i++) w[i] = ~0ull; w[W - 1] &= LAST; }
    void reset(int i) { chk(i); w[i >> 6] &= ~(1ull << (i & 63)); }
    void reset() { for (int i = 0; i < W; i++) w[i] = 0; }
    void flip(int i) { chk(i); w[i >> 6] ^= 1ull << (i & 63); }
    void flip() { for (int i = 0; i < W; i++) w[i] = ~w[i]; w[W - 1] &= LAST; }
    void trim(int m) {                                                                       // optional
        assert(0 <= m && m <= N);
        int k = m >> 6, b = m & 63;
        for (int i = k + (b ? 1 : 0); i < W; i++) w[i] = 0;
        if (b) w[k] &= ~0ull >> (64 - b);
    }

    Bits operator|(const Bits &o) const { Bits r; for (int i = 0; i < W; i++) r.w[i] = w[i] | o.w[i]; return r; }
    Bits operator&(const Bits &o) const { Bits r; for (int i = 0; i < W; i++) r.w[i] = w[i] & o.w[i]; return r; }
    Bits operator^(const Bits &o) const { Bits r; for (int i = 0; i < W; i++) r.w[i] = w[i] ^ o.w[i]; return r; }
    Bits operator~() const { Bits r; for (int i = 0; i < W; i++) r.w[i] = ~w[i]; r.w[W - 1] &= LAST; return r; }
    Bits operator<<(int s) const {
        assert(0 <= s);
        if (s >= N) return Bits();
        Bits r;
        int ws = s >> 6, bs = s & 63;
        for (int i = W - 1; i >= ws; i--) {
            r.w[i] = w[i - ws] << bs;
            if (bs && i > ws) r.w[i] |= w[i - ws - 1] >> (64 - bs);
        }
        r.w[W - 1] &= LAST;
        return r;
    }
    Bits operator>>(int s) const {
        assert(0 <= s);
        if (s >= N) return Bits();
        Bits r;
        int ws = s >> 6, bs = s & 63;
        for (int i = 0; i + ws < W; i++) {
            r.w[i] = w[i + ws] >> bs;
            if (bs && i + ws + 1 < W) r.w[i] |= w[i + ws + 1] << (64 - bs);
        }
        return r;
    }
    Bits operator-(const Bits &o) const {
        Bits r;
        unsigned long long borrow = 0;
        for (int i = 0; i < W; i++) {
            unsigned long long s = w[i] - o.w[i], d = s - borrow;
            borrow = (ull)(w[i] < o.w[i]) | (ull)(s < borrow);
            r.w[i] = d;
        }
        r.w[W - 1] &= LAST;
        return r;
    }
    Bits operator+(const Bits &o) const {
        Bits r;
        unsigned long long carry = 0;
        for (int i = 0; i < W; i++) {
            unsigned long long s = w[i] + o.w[i], d = s + carry;
            carry = (ull)(s < w[i]) | (ull)(d < s);
            r.w[i] = d;
        }
        r.w[W - 1] &= LAST;
        return r;
    }
    Bits &operator|=(const Bits &o) { for (int i = 0; i < W; i++) w[i] |= o.w[i]; return *this; }
    Bits &operator&=(const Bits &o) { for (int i = 0; i < W; i++) w[i] &= o.w[i]; return *this; }
    Bits &operator^=(const Bits &o) { for (int i = 0; i < W; i++) w[i] ^= o.w[i]; return *this; }
    Bits &operator-=(const Bits &o) { return *this = *this - o; }
    Bits &operator+=(const Bits &o) { return *this = *this + o; }
    Bits &operator<<=(int s) { return *this = *this << s; }
    Bits &operator>>=(int s) { return *this = *this >> s; }

    int count() const { int s = 0; for (int i = 0; i < W; i++) s += __builtin_popcountll(w[i]); return s; }
    bool any() const { for (int i = 0; i < W; i++) if (w[i]) return true; return false; }
    bool none() const { return !any(); }
    bool all() const { return count() == N; }
    int find_first() const {                                                                 // optional
        for (int i = 0; i < W; i++) if (w[i]) return i * 64 + __builtin_ctzll(w[i]);
        return N;
    }
    int find_next(int i) const {                                                             // optional
        int p = i + 1;
        if (p >= N) return N;
        int k = p >> 6;
        unsigned long long t = w[k] & (~0ull << (p & 63));
        while (true) {
            if (t) return k * 64 + __builtin_ctzll(t);
            if (++k == W) return N;
            t = w[k];
        }
    }
    string to_string() const {                                                               // optional
        string s(N, '0');
        for (int i = 0; i < N; i++) if ((w[i >> 6] >> (i & 63)) & 1ull) s[N - 1 - i] = '1';
        return s;
    }

    friend bool operator==(const Bits &a, const Bits &b) {
        for (int i = 0; i < W; i++) if (a.w[i] != b.w[i]) return false;
        return true;
    }
    friend bool operator!=(const Bits &a, const Bits &b) { return !(a == b); }
};
