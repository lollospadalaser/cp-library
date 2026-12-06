// Complete example: geo.hpp on ABC467 D "Concentric Circles".
// Two circles with a common centre must exist: C1 through P and Q, C2 through R and S.
// The centre of every circle through P,Q lies on the perpendicular bisector of PQ, so the answer is
// "Yes" exactly when the two bisectors meet -- i.e. they are not parallel (unique meeting point)
// or they are the same line (infinitely many). line_inter() returns false precisely when they are
// parallel, so no gcd or normalisation code is needed here.
//
// Input:
//   T                          then T cases
//   Px Py Qx Qy Rx Ry Sx Sy    each in [-1e9, 1e9], (Px,Py)!=(Qx,Qy), (Rx,Ry)!=(Sx,Sy)
// Output:
//   Yes / No per case
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_geo.cpp -o ex_geo
#include "geo.hpp"
#include <cstdio>

int main() {
    int T;
    if (scanf("%d", &T) != 1) return 1;
    while (T--) {
        pt p, q, r, s;
        scanf("%lld %lld %lld %lld %lld %lld %lld %lld",
              &p.x, &p.y, &q.x, &q.y, &r.x, &r.y, &s.x, &s.y);
        line l1 = perp_bisector(p, q), l2 = perp_bisector(r, s);
        qpt o;
        bool ok = line_inter(l1, l2, o) || same_line(l1, l2);
        puts(ok ? "Yes" : "No");
    }
}
