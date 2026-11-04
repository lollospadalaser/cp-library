// bench_geo.cpp — what geo.hpp costs, measured against the reference templates it competes with.
// The references are pasted here (macros expanded, nothing else changed) so the comparison runs in one
// process on one input, best of 5:
//   KACTL   ConvexHull.h (buffer form), PolygonArea.h, InsidePolygon.h, SegmentIntersection.h
//   Boboge  checkcapSegSeg (Point<T> template, T = long long), checkinPoly
//   plain   atan2 polar sort, long-double Cramer line intersection
// Every section also compares ANSWERS, because a faster wrong routine is not faster.
// Build: clang++ -std=c++17 -O2 -I .. bench_geo.cpp -o bench_geo      Run: ./bench_geo
#include "geo.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <set>

using clk = std::chrono::steady_clock;
static size_t sink = 0;

template <class F> double best_ns(int reps, F f) {
    double best = 1e18;
    for (int r = 0; r < reps; r++) {
        auto t0 = clk::now();
        sink += f();
        double ns = std::chrono::duration<double, std::nano>(clk::now() - t0).count();
        best = std::min(best, ns);
    }
    return best;
}

// ---------------- reference implementations (KACTL, special names) ----------------
struct R {
    ll x = 0, y = 0;
    R operator+(R b) const { return {x + b.x, y + b.y}; }
    R operator-(R b) const { return {x - b.x, y - b.y}; }
    R operator*(ll d) const { return {x * d, y * d}; }
    R operator/(ll d) const { return {x / d, y / d}; }
    bool operator<(R b) const { return x != b.x ? x < b.x : y < b.y; }
    bool operator==(R b) const { return x == b.x && y == b.y; }
    ll dot(R b) const { return x * b.x + y * b.y; }
    ll cross(R b) const { return x * b.y - y * b.x; }
    ll cross(R a, R b) const { return (a - *this).cross(b - *this); }   // KACTL: cross(a,b,c)
    ll dist2() const { return x * x + y * y; }
    double dist() const { return std::sqrt((double)dist2()); }
};

// KACTL ConvexHull.h — exactly their algorithm, macros expanded
vector<R> kactl_convexHull(vector<R> pts) {
    if (pts.size() <= 1) return pts;
    sort(pts.begin(), pts.end());
    vector<R> h(pts.size() + 1);
    int s = 0, t = 0;
    for (int it = 2; it--; s = --t, reverse(pts.begin(), pts.end()))
        for (R p : pts) {
            while (t >= s + 2 && h[t - 2].cross(h[t - 1], p) <= 0) t--;
            h[t++] = p;
        }
    return {h.begin(), h.begin() + t - (t == 2 && h[0] == h[1])};
}

// KACTL PolygonArea.h
ll kactl_area2(vector<R> &v) {
    ll a = v.back().cross(v[0]);
    for (size_t i = 0; i + 1 < v.size(); i++) a += v[i].cross(v[i + 1]);
    return a;
}

// KACTL OnSegment.h + InsidePolygon.h (strict=false: boundary counts as inside)
bool kactl_onSeg(R s, R e, R p) { return p.cross(s, e) == 0 && (s - p).dot(e - p) <= 0; }
bool kactl_inPoly(vector<R> &p, R a) {
    int cnt = 0, n = p.size();
    for (int i = 0; i < n; i++) {
        R q = p[(i + 1) % n];
        if (kactl_onSeg(p[i], q, a)) return true;
        cnt ^= ((a.y < p[i].y) - (a.y < q.y)) * a.cross(p[i], q) > 0;
    }
    return cnt;
}

// KACTL SegmentIntersection.h (returns the points; ll positions are truncated, as documented)
vector<R> kactl_segInter(R a, R b, R c, R d) {
    auto oa = c.cross(d, a), ob = c.cross(d, b), oc = a.cross(b, c), od = a.cross(b, d);
    auto sgn = [](ll v) { return (v > 0) - (v < 0); };
    if (sgn(oa) * sgn(ob) < 0 && sgn(oc) * sgn(od) < 0) return {(a * ob - b * oa) / (ob - oa)};
    set<R> s;
    if (kactl_onSeg(c, d, a)) s.insert(a);
    if (kactl_onSeg(c, d, b)) s.insert(b);
    if (kactl_onSeg(a, b, c)) s.insert(c);
    if (kactl_onSeg(a, b, d)) s.insert(d);
    return {s.begin(), s.end()};
}

// ---------------- Boboge checkcapSegSeg / checkinPoly, T = long long ----------------
// Their Point<T> with isInt dispatch: dis_to_line returns the CROSS (not a distance) for integers and
// on_seg then compares it against eps, which is why the integer path can only detect an endpoint touch.
struct BP {
    ll x = 0, y = 0;
    static int sgn(ll v) { return (v > 0) - (v < 0); }
    BP operator+(BP b) const { return {x + b.x, y + b.y}; }
    BP operator-(BP b) const { return {x - b.x, y - b.y}; }
    BP operator*(ll b) const { return {x * b, y * b}; }
    BP operator/(ll b) const { return {x / b, y / b}; }
    bool operator==(BP b) const { return x == b.x && y == b.y; }
    ll dot(BP b) const { return x * b.x + y * b.y; }
    ll cross(BP b) const { return x * b.y - y * b.x; }
    ll len2() const { return x * x + y * y; }
    ll len() const { return (ll)std::sqrt((double)len2()); }
    ll dis_to_line(BP a, BP b) const { return (*this - a).cross(b - a); }
    ll project_len(BP a, BP b) const { return (*this - a).dot(b - a); }
    double dis_to_seg(BP a, BP b) const {
        if (project_len(a, b) <= 0) return (*this - a).len();
        if (project_len(b, a) <= 0) return (*this - b).len();
        return std::fabs((double)dis_to_line(a, b));
    }
    bool on_seg(BP a, BP b) const { return dis_to_seg(a, b) <= 1e-9; }
};
int boboge_checkcapSegSeg(BP a, BP b, BP c, BP d) {
    auto s1 = a == b ? 0 : BP::sgn(c.dis_to_line(a, b));
    auto s2 = a == b ? 0 : BP::sgn(d.dis_to_line(a, b));
    auto s3 = c == d ? 0 : BP::sgn(a.dis_to_line(c, d));
    auto s4 = c == d ? 0 : BP::sgn(b.dis_to_line(c, d));
    if (s1 * s2 < 0 && s3 * s4 < 0) return 1;
    if (c.on_seg(a, b)) return 2;
    if (d.on_seg(a, b)) return 2;
    if (a.on_seg(c, d)) return 2;
    if (b.on_seg(c, d)) return 2;
    return 0;
}
int boboge_checkinPoly(BP a, const vector<BP> &poly) {
    int cnt = 0, n = poly.size();
    for (int i = 0; i < n; i++) {
        BP p = poly[i], q = poly[(i + 1) % n];
        if (a.on_seg(p, q)) return 2;
        int sgn1 = (a.y > p.y) - (a.y < p.y), sgn2 = (a.y > q.y) - (a.y < q.y);
        if ((sgn2 - sgn1) * BP::sgn(a.dis_to_line(p, q)) > 0) cnt -= sgn2 - sgn1;
    }
    return cnt == 0 ? 0 : 1;
}

int main() {
    std::mt19937_64 rng(2026);
    auto rnd = [&](ll lo, ll hi) { return (ll)(rng() % (unsigned long long)(hi - lo + 1)) + lo; };
    const ll C = 1000000000;

    // ---- 1. segment intersection: 2e6 pairs, mine vs Boboge vs KACTL
    const int NS = 2000000;
    vector<array<ll, 4>> seg(NS), seg2(NS);
    for (int i = 0; i < NS; i++) {
        ll x = rnd(-C, C), y = rnd(-C, C);
        seg[i] = {x, y, x + rnd(-C / 4, C / 4), y + rnd(-C / 4, C / 4)};
        if (i % 3 == 0) seg2[i] = {seg[i][2], seg[i][3], rnd(-C, C), rnd(-C, C)};   // shared endpoint
        else seg2[i] = {rnd(-C, C), rnd(-C, C), rnd(-C, C), rnd(-C, C)};
    }
    size_t agree_b = 0, agree_k = 0;
    double t_mine = best_ns(5, [&] {
        size_t s = 0;
        for (int i = 0; i < NS; i++)
            s += seg_int({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                         {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]});
        return s;
    });
    double t_bob = best_ns(5, [&] {
        size_t s = 0;
        for (int i = 0; i < NS; i++)
            s += boboge_checkcapSegSeg({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                                       {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]});
        return s;
    });
    double t_kactl = best_ns(5, [&] {
        size_t s = 0;
        for (int i = 0; i < NS; i++)
            s += kactl_segInter({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                                {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]}).size();
        return s;
    });
    for (int i = 0; i < NS; i++) {
        int m = seg_int({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                        {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]});
        int b = boboge_checkcapSegSeg({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                                      {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]});
        size_t k = kactl_segInter({seg[i][0], seg[i][1]}, {seg[i][2], seg[i][3]},
                                  {seg2[i][0], seg2[i][1]}, {seg2[i][2], seg2[i][3]}).size();
        agree_b += (m == b);
        agree_k += ((m == 0) == (k == 0));
    }
    printf("seg_int      x%dk  mine %6.1f ns/op | Boboge %6.1f (%zu/%d answers equal) | KACTL %6.1f (boolean %zu/%d)\n",
           NS / 1000, t_mine / NS, t_bob / NS, agree_b, NS, t_kactl / NS, agree_k, NS);

    // ---- 2. point in polygon: 16 convex-ish vertices, 2e6 queries
    const int NQ = 2000000, NV = 16;
    vector<Pt> poly;
    for (int i = 0; i < NV; i++) {
        double a = 2 * M_PI * i / NV;
        poly.push_back({(ll)(C * std::cos(a)), (ll)(C * std::sin(a))});
    }
    vector<R> rpoly;
    vector<BP> bpoly;
    for (auto &p : poly) rpoly.push_back({p.x, p.y}), bpoly.push_back({p.x, p.y});
    vector<Pt> qs;
    for (int i = 0; i < NQ; i++) qs.push_back({rnd(-2 * C, 2 * C), rnd(-2 * C, 2 * C)});
    size_t in_mine = 0, agree_k2 = 0, agree_b2 = 0;
    double t_ip = best_ns(5, [&] {
        size_t s = 0;
        for (auto &q : qs) s += in_poly(poly, q);
        return s;
    });
    double t_ipk = best_ns(5, [&] {
        size_t s = 0;
        for (auto &q : qs) s += kactl_inPoly(rpoly, {q.x, q.y});
        return s;
    });
    double t_ipb = best_ns(5, [&] {
        size_t s = 0;
        for (auto &q : qs) s += boboge_checkinPoly({q.x, q.y}, bpoly);
        return s;
    });
    for (auto &q : qs) {
        int m = in_poly(poly, q);
        agree_k2 += ((m != 0) == kactl_inPoly(rpoly, {q.x, q.y}));
        agree_b2 += (m == boboge_checkinPoly({q.x, q.y}, bpoly));
        in_mine += m;
    }
    printf("in_poly      x%dk  mine %6.1f ns/op | KACTL %6.1f (%zu/%d) | Boboge %6.1f (%zu/%d)\n",
           NQ / 1000, t_ip / NQ, t_ipk / NQ, agree_k2, NQ, t_ipb / NQ, agree_b2, NQ);

    // ---- 3. convex hull: 1e5 points, 10 runs
    const int NH = 100000;
    vector<Pt> pts;
    for (int i = 0; i < NH; i++) pts.push_back({rnd(-C, C), rnd(-C, C)});
    vector<R> rpts;
    for (auto &p : pts) rpts.push_back({p.x, p.y});
    size_t hm = 0, hk = 0;
    double t_h = best_ns(10, [&] { auto h = convex_hull(pts); hm = h.size(); return h.size() + (size_t)area2(h); });
    double t_hk = best_ns(10, [&] { auto h = kactl_convexHull(rpts); hk = h.size(); return h.size(); });
    printf("convex_hull  x%d   mine %7.3f ms | KACTL %7.3f ms   (|hull| mine %zu, KACTL %zu)\n",
           NH, t_h / 1e6, t_hk / 1e6, hm, hk);

    // ---- 4. area2 of a 1e6-vertex polygon
    const int NA = 1000000;
    vector<Pt> big;
    vector<R> rbig;
    for (int i = 0; i < NA; i++) {
        big.push_back({rnd(-C, C), rnd(-C, C)});
        rbig.push_back({big.back().x, big.back().y});
    }
    double t_a = best_ns(20, [&] { return (size_t)area2(big); });
    double t_ak = best_ns(20, [&] { return (size_t)kactl_area2(rbig); });
    printf("area2        x%dk  mine %6.1f ns/op | KACTL %6.1f ns/op   (equal: %d)\n",
           NA / 1000, t_a / NA, t_ak / NA, (long long)area2(big) == (long long)kactl_area2(rbig));

    // ---- 5. polar sort: 1e5 points
    const int NP = 100000;
    vector<Pt> pv;
    for (int i = 0; i < NP; i++) pv.push_back({rnd(-C, C), rnd(-C, C)});
    vector<Pt> pv2 = pv;
    double t_p = best_ns(20, [&] {
        pv2 = pv;
        polar_sort(pv2);
        return (size_t)pv2.size() + (size_t)pv2[0].x;
    });
    double t_pa = best_ns(20, [&] {
        pv2 = pv;
        sort(pv2.begin(), pv2.end(), [](const Pt &a, const Pt &b) {
            return atan2((double)a.y, (double)a.x) < atan2((double)b.y, (double)b.x);
        });
        return (size_t)pv2.size() + (size_t)pv2[0].x;
    });
    printf("polar_sort   x%dk  mine %7.3f ms | atan2 %7.3f ms\n", NP, t_p / 1e6, t_pa / 1e6);

    // ---- 6. line intersection: 2e6 pairs, exact QPt vs long double Cramer
    const int NL = 2000000;
    vector<array<ll, 4>> ln(NL), ln2(NL);
    for (int i = 0; i < NL; i++) {
        ll x = rnd(-C, C), y = rnd(-C, C);
        ln[i] = {x, y, rnd(-C, C), rnd(-C, C)};
        ln2[i] = {x / 2, y, rnd(-C, C), rnd(-C, C)};
    }
    size_t hits = 0;
    double t_l = best_ns(5, [&] {
        size_t s = 0;
        for (int i = 0; i < NL; i++) {
            Line a = line_of({ln[i][0], ln[i][1]}, {ln[i][2], ln[i][3]});
            Line b = line_of({ln2[i][0], ln2[i][1]}, {ln2[i][2], ln2[i][3]});
            QPt o;
            if (line_inter(a, b, o)) s += (size_t)(o.x & 1);
            else s += 1;
        }
        return s;
    });
    double t_ld = best_ns(5, [&] {
        size_t s = 0;
        for (int i = 0; i < NL; i++) {
            long double x1 = ln[i][0], y1 = ln[i][1], x2 = ln[i][2], y2 = ln[i][3];
            long double x3 = ln2[i][0], y3 = ln2[i][1], x4 = ln2[i][2], y4 = ln2[i][3];
            long double d = (x2 - x1) * (y4 - y3) - (y2 - y1) * (x4 - x3);
            if (d != 0) {
                long double t = ((x3 - x1) * (y4 - y3) - (y3 - y1) * (x4 - x3)) / d;
                s += (size_t)(x1 + t * (x2 - x1) != 0);
            } else s += 1;
        }
        return s;
    });
    printf("line_inter   x%dk  mine %6.1f ns/op (exact QPt) | long double %6.1f ns/op\n", NL / 1000, t_l / NL, t_ld / NL);

    printf("\nchecksum %zu (keeps the compiler honest)\n", sink);
    return 0;
}
