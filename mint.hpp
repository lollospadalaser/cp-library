#pragma once
// mint.hpp — contest edition. Every + - * / is taken modulo P, so you never write % P and never overflow.
//   mint<P>: P is a compile-time constant, default 1e9 + 7 — you pick it where you write the code.
//   e.g.  mint<> a = 5, b = 3; a = a * b / (a + b);      using Z = mint<998244353>;
//         cin >> a;  cout << a;
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include <cassert>
#include <iostream>
using namespace std;

using u32 = unsigned;
using u64 = unsigned long long;

template <int P = 1000000007>
struct mint {
    static_assert(P >= 1, "mint<P>: P must be positive");
    u32 x;

    constexpr mint() : x(0) {}
    constexpr mint(long long v) : x(0) { v %= P; x = u32(v < 0 ? v + P : v); }

    static constexpr int mod() { return P; }
    constexpr int val() const { return int(x); }                                        // optional
    constexpr explicit operator int() const { return int(x); }                          // optional
    static constexpr mint raw(u32 v) { mint r; r.x = v; return r; }                     // optional

    constexpr mint pow(long long b) const {
        bool neg = b < 0;
        u64 e = neg ? u64(0) - u64(b) : u64(b);
        mint a = neg ? inv() : *this, r = 1;
        while (e) { if (e & 1) r *= a; a *= a, e >>= 1; }
        return r;
    }
    constexpr mint inv() const {
        if constexpr (P == 1) return mint(0);
        assert(x != 0);
        long long a = x, b = P, u = 1, v = 0;
        while (b) { long long t = a / b, na = b, nu = v; b = a - t * b, a = na, v = u - t * v, u = nu; }
        assert(a == 1);
        return mint(u);
    }

    constexpr mint &operator+=(const mint &r) { x += r.x; if (x >= u32(P)) x -= P; return *this; }
    constexpr mint &operator-=(const mint &r) { if (x < r.x) x += P; x -= r.x; return *this; }
    constexpr mint &operator*=(const mint &r) { x = u32(u64(x) * r.x % P); return *this; }
    constexpr mint &operator/=(const mint &r) { return *this *= r.inv(); }
    constexpr mint operator-() const { return x ? mint(P - x) : mint(0); }

    friend constexpr mint operator+(mint a, const mint &b) { return a += b; }
    friend constexpr mint operator-(mint a, const mint &b) { return a -= b; }
    friend constexpr mint operator*(mint a, const mint &b) { return a *= b; }
    friend constexpr mint operator/(mint a, const mint &b) { return a /= b; }
    friend constexpr bool operator==(const mint &a, const mint &b) { return a.x == b.x; }
    friend constexpr bool operator!=(const mint &a, const mint &b) { return a.x != b.x; }

    friend istream &operator>>(istream &is, mint &a) { long long v; is >> v; a = mint(v); return is; }  // optional
    friend ostream &operator<<(ostream &os, const mint &a) { return os << a.x; }                        // optional
};
