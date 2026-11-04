#pragma once
// geo.hpp — exact integer geometry for 2D predicates. No eps anywhere: every decision is computed in
//   __int128 and compared as an exact integer sign, so |coord| <= 2^31-1 is safe (the widest int64
//   quantity, the c of a perp_bisector, reaches 2*M^2 ~ 9.2e18 there and every product that can exceed
//   int64 is widened; at M = 2^31 line_of overflows and perp_bisector's c narrows, silently).
//   Pt is an integer point; Line is a normalised line a*x + b*y + c = 0; QPt is an exact rational point.
//   Constructions that are irrational by nature (circle-line, angles, distances) belong to geo_extra.hpp.
// Everything else: see README.md. Members marked "optional" can be deleted if unused.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <vector>
using namespace std;
using ll = long long;
using i128 = __int128_t;

struct Pt {
    ll x = 0, y = 0;
    Pt operator+(const Pt &o) const { return {x + o.x, y + o.y}; }
    Pt operator-(const Pt &o) const { return {x - o.x, y - o.y}; }
    Pt operator*(ll k) const { return {x * k, y * k}; }                    // optional
    bool operator==(const Pt &o) const { return x == o.x && y == o.y; }
    bool operator<(const Pt &o) const { return x != o.x ? x < o.x : y < o.y; }
    i128 dot(const Pt &o) const { return (i128)x * o.x + (i128)y * o.y; }
    i128 cross(const Pt &o) const { return (i128)x * o.y - (i128)y * o.x; }  // signed area, |u||v|sin
    i128 len2() const { return dot(*this); }                                  // squared distance to origin
    Pt rot90() const { return {-y, x}; }                                      // optional, rotates +90 deg
};
i128 dist2(const Pt &a, const Pt &b) { return (b - a).len2(); }               // optional
int sgn(i128 v) { return (v > 0) - (v < 0); }
i128 igcd(i128 a, i128 b) {              // gcd on __int128 (std::gcd stops at 64 bits)
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { i128 t = a % b; a = b; b = t; }
    return a;
}

// +1: c is to the LEFT of a->b (ccw), -1: right, 0: collinear. The one primitive everything else uses.
int orient(const Pt &a, const Pt &b, const Pt &c) { return sgn((b - a).cross(c - a)); }

bool on_seg(const Pt &a, const Pt &b, const Pt &p) {   // p on the CLOSED segment ab; a == b allowed
    return orient(a, b, p) == 0 &&
           min(a.x, b.x) <= p.x && p.x <= max(a.x, b.x) &&
           min(a.y, b.y) <= p.y && p.y <= max(a.y, b.y);
}

// 0: disjoint, 1: proper crossing, 2: touching / overlapping (an endpoint or a collinear chunk).
int seg_int(const Pt &a, const Pt &b, const Pt &c, const Pt &d) {
    int o1 = orient(a, b, c), o2 = orient(a, b, d), o3 = orient(c, d, a), o4 = orient(c, d, b);
    if (o1 * o2 < 0 && o3 * o4 < 0) return 1;
    if (on_seg(a, b, c) || on_seg(a, b, d) || on_seg(c, d, a) || on_seg(c, d, b)) return 2;
    return 0;
}

// a*x + b*y + c = 0. Canonical form (the only one per line): gcd(|a|,|b|,c) = 1 and a > 0, or a == 0 && b > 0.
// Two Lines are the same line iff their triples are equal -- that is what normalisation buys you.
struct Line { ll a = 0, b = 0, c = 0; };

Line norm_line(ll a, ll b, ll c) {
    ll g = (ll)igcd(igcd(a, b), c);
    if (g > 1) a /= g, b /= g, c /= g;
    if (a < 0 || (a == 0 && (b < 0 || (b == 0 && c < 0)))) a = -a, b = -b, c = -c;
    return {a, b, c};
}
Line line_of(const Pt &p, const Pt &q) {            // through p and q; p == q aborts (two builds)
    assert(!(p == q));
    if (p == q) abort();
    ll a = q.y - p.y, b = p.x - q.x;
    return norm_line(a, b, -(a * p.x + b * p.y));
}
Line perp_bisector(const Pt &p, const Pt &q) {      // locus of X with |X-p| = |X-q|; p == q aborts
    assert(!(p == q));
    if (p == q) abort();
    i128 c = (i128)p.x * p.x + (i128)p.y * p.y - (i128)q.x * q.x - (i128)q.y * q.y;
    return norm_line(2 * (q.x - p.x), 2 * (q.y - p.y), (ll)c);
}
bool same_line(Line l, Line m) {
    l = norm_line(l.a, l.b, l.c), m = norm_line(m.a, m.b, m.c);
    return l.a == m.a && l.b == m.b && l.c == m.c;
}
// optional: sign of the canonical expression a*x + b*y + c. Normalisation fixes the global sign, so this
// is orient(p,q,X) or its NEGATIVE depending on the line -- it is the half-plane test, not "left of
// p->q". Use orient(a,b,X) whenever you mean left/right of a directed line.
int line_sgn(const Line &l, const Pt &p) {
    return sgn((i128)l.a * p.x + (i128)l.b * p.y + l.c);
}

struct QPt {                                        // exact point (x/d, y/d), d > 0, gcd(x,y,d) = 1
    i128 x = 0, y = 0, d = 1;
    long double lx() const { return (long double)x / (long double)d; }   // optional
    long double ly() const { return (long double)y / (long double)d; }   // optional
};
// false <=> the lines are parallel (including identical). No division, no floating point.
bool line_inter(const Line &l, const Line &m, QPt &out) {
    i128 det = (i128)l.a * m.b - (i128)m.a * l.b;
    if (det == 0) return false;
    i128 x = (i128)l.b * m.c - (i128)m.b * l.c, y = (i128)m.a * l.c - (i128)l.a * m.c;
    if (det < 0) det = -det, x = -x, y = -y;
    i128 g = igcd(igcd(x, y), det);
    out = {x / g, y / g, det / g};
    return true;
}

// Doubled SIGNED area (shoelace). Positive for counter-clockwise, exact for any |coord| <= 1e9.
i128 area2(const vector<Pt> &p) {
    i128 s = 0;
    for (int i = 0, n = p.size(); i < n; i++) s += p[i].cross(p[(i + 1) % n]);
    return s;
}

// Convex hull, monotone chain, counter-clockwise, first point NOT repeated. O(n log n).
// keep_collinear = true keeps the points lying on the hull edges. Duplicates are removed, so < 3 distinct
// points come back sorted. All-collinear input is a segment: its two endpoints, or every distinct point
// in order when keep_collinear is set (the monotone chain would otherwise emit 2n-2 entries with repeats).
vector<Pt> convex_hull(vector<Pt> p, bool keep_collinear = false) {
    sort(p.begin(), p.end());
    p.erase(unique(p.begin(), p.end()), p.end());
    int n = p.size();
    if (n < 3) return p;
    bool flat = true;
    for (int i = 2; i < n && flat; i++) flat = orient(p[0], p[1], p[i]) == 0;
    if (flat) return keep_collinear ? p : vector<Pt>{p[0], p[n - 1]};
    auto bad = [&](const Pt &a, const Pt &b, const Pt &c) {
        int o = orient(a, b, c);
        return keep_collinear ? o < 0 : o <= 0;
    };
    vector<Pt> h;
    for (int i = 0; i < n; i++) {
        while (h.size() >= 2 && bad(h[h.size() - 2], h.back(), p[i])) h.pop_back();
        h.push_back(p[i]);
    }
    for (int i = n - 2, lim = h.size() + 1; i >= 0; i--) {
        while ((int)h.size() >= lim && bad(h[h.size() - 2], h.back(), p[i])) h.pop_back();
        h.push_back(p[i]);
    }
    h.pop_back();
    return h;
}

// 0: outside, 1: strictly inside, 2: on the boundary. Ray to +x, half-open in y, so vertices and
// horizontal edges are counted exactly once and vertices need no special case.
int in_poly(const vector<Pt> &poly, const Pt &p) {
    int n = poly.size(), cnt = 0;
    for (int i = 0; i < n; i++) {
        const Pt &a = poly[i], &b = poly[(i + 1) % n];
        if (on_seg(a, b, p)) return 2;
        if ((a.y > p.y) != (b.y > p.y)) {
            int s = orient(a, b, p);                       // s != 0 here (on_seg already failed)
            if ((b.y > a.y) == (s > 0)) cnt ^= 1;
        }
    }
    return cnt;
}

// Sort by polar angle around o: counter-clockwise from the +x axis, ties (same ray) nearest first.
void polar_sort(vector<Pt> &v, const Pt &o = Pt()) {                                // optional
    auto half = [&](const Pt &p) { return (p.y - o.y) > 0 || ((p.y - o.y) == 0 && (p.x - o.x) > 0) ? 0 : 1; };
    sort(v.begin(), v.end(), [&](const Pt &p, const Pt &q) {
        int hp = half(p), hq = half(q);
        if (hp != hq) return hp < hq;
        int s = sgn((p - o).cross(q - o));
        if (s != 0) return s > 0;
        return (p - o).len2() < (q - o).len2();
    });
}
