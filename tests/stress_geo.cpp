// stress_geo.cpp — stdin/stdout shell around geo.hpp, driven by tests/stress_geo.py (exact Fraction oracle).
// ops: 1 seg_int | 2 in_poly | 3 hull | 4 perp_bisector quad | 5 line_of quad | 6 polar_sort
//      7 area2 | 8 hull(keep_collinear)
#include "geo.hpp"
#include <cstdio>
#include <iostream>

static void pr(__int128 v) {
    if (v == 0) { putchar('0'); return; }
    if (v < 0) putchar('-'), v = -v;
    char b[48]; int i = 0;
    while (v) b[i++] = char('0' + int(v % 10)), v /= 10;
    while (i) putchar(b[--i]);
}

int main() {
    int T; scanf("%d", &T);
    while (T--) {
        int op; scanf("%d", &op);
        if (op == 1) {
            ll x1, y1, x2, y2, x3, y3, x4, y4;
            scanf("%lld %lld %lld %lld %lld %lld %lld %lld", &x1, &y1, &x2, &y2, &x3, &y3, &x4, &y4);
            printf("%d\n", seg_int({x1, y1}, {x2, y2}, {x3, y3}, {x4, y4}));
        } else if (op == 2) {
            int n; scanf("%d", &n);
            vector<Pt> p(n);
            for (auto &q : p) scanf("%lld %lld", &q.x, &q.y);
            Pt a; scanf("%lld %lld", &a.x, &a.y);
            printf("%d\n", in_poly(p, a));
        } else if (op == 3 || op == 8) {
            int n; scanf("%d", &n);
            vector<Pt> p(n);
            for (auto &q : p) scanf("%lld %lld", &q.x, &q.y);
            auto h = convex_hull(p, op == 8);
            printf("%d", (int)h.size());
            for (auto &q : h) printf(" %lld %lld", q.x, q.y);
            putchar(' '); pr(area2(h)); putchar('\n');
        } else if (op == 4 || op == 5) {
            Pt p, q, r, s;
            scanf("%lld %lld %lld %lld %lld %lld %lld %lld", &p.x, &p.y, &q.x, &q.y, &r.x, &r.y, &s.x, &s.y);
            Line l1 = (op == 4) ? perp_bisector(p, q) : line_of(p, q);
            Line l2 = (op == 4) ? perp_bisector(r, s) : line_of(r, s);
            QPt o;
            bool hit = line_inter(l1, l2, o);
            if (hit) { pr(1); putchar(' '); pr(o.x); putchar(' '); pr(o.y); putchar(' '); pr(o.d); }
            else pr(0);
            putchar(' '); pr(same_line(l1, l2) ? 1 : 0);
            putchar('\n');
        } else if (op == 6) {
            int n; scanf("%d", &n);
            vector<Pt> v(n);
            for (auto &q : v) scanf("%lld %lld", &q.x, &q.y);
            polar_sort(v);
            for (int i = 0; i < n; i++) { printf("%lld %lld%c", v[i].x, v[i].y, i + 1 == n ? '\n' : ' '); }
        } else if (op == 7) {
            int n; scanf("%d", &n);
            vector<Pt> p(n);
            for (auto &q : p) scanf("%lld %lld", &q.x, &q.y);
            pr(area2(p)); putchar('\n');
        }
    }
}
