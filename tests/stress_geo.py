#!/usr/bin/env python3
"""stress_geo.py — exact-oracle differential fuzz for libraries/geo.hpp.

The oracle uses a DIFFERENT method than the header on purpose:
  seg_int     : parametric solve with Fraction (division)  vs  orient() side tests
  in_poly     : ray cast with an explicit rational x-intersection, [y1,y2) convention
                vs  cross-product sign test, (a.y>p.y)!=(b.y>p.y) convention
  hull        : brute force "(i,j) is a hull edge iff every k is on its left", shoelace
                over the surviving directed edges  vs  monotone chain
  area2       : shoelace in Python ints (independent of the C++ loop shape)
  line ops    : 2x2 Cramer with Fraction, consistency via augmented-row proportionality
                vs  gcd-normalised (a,b,c) triples
  polar_sort  : pairwise angle monotonicity with exact crosses + distance tie-break

Build:  clang++ -std=c++17 -O2 -I .. tests/stress_geo.cpp -o $SCRATCH/stress_geo
Run:    python3 tests/stress_geo.py $SCRATCH/stress_geo [scale]
"""
import random
import subprocess
import sys
from fractions import Fraction


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def on_seg_exact(a, b, p):
    if cross(a, b, p) != 0:
        return False
    return (min(a[0], b[0]) <= p[0] <= max(a[0], b[0])
            and min(a[1], b[1]) <= p[1] <= max(a[1], b[1]))


def seg_int_oracle(a, b, c, d):
    if a == b:                                    # degenerate segment = single point
        return 2 if on_seg_exact(c, d, a) else 0
    if c == d:
        return 2 if on_seg_exact(a, b, c) else 0
    px, py = b[0] - a[0], b[1] - a[1]
    qx, qy = d[0] - c[0], d[1] - c[1]
    wx, wy = c[0] - a[0], c[1] - a[1]
    den = qx * py - px * qy
    if den != 0:
        t = Fraction(qx * wy - wx * qy, den)
        u = Fraction(px * wy - wx * py, den)
        if not (0 <= t <= 1 and 0 <= u <= 1):
            return 0
        return 1 if (0 < t < 1 and 0 < u < 1) else 2
    if px * wy - py * wx != 0:
        return 0                                  # parallel, not collinear
    k = 0 if abs(px) >= abs(py) else 1
    lo1, hi1 = sorted((a[k], b[k]))
    lo2, hi2 = sorted((c[k], d[k]))
    return 0 if (hi1 < lo2 or hi2 < lo1) else 2


def in_poly_oracle(poly, p):
    n, inside = len(poly), False
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        if on_seg_exact(a, b, p):
            return 2
        if (a[1] <= p[1] < b[1]) or (b[1] <= p[1] < a[1]):
            x = Fraction(a[0]) + Fraction((b[0] - a[0]) * (p[1] - a[1]), (b[1] - a[1]))
            if x > p[0]:
                inside = not inside
    return 1 if inside else 0


def is_extreme(p, others):
    """p is outside the interior of conv(others) <=> some closed half-plane through p holds all others
    <=> between two consecutive directions (sorted by angle) there is a gap >= pi."""
    d = [(q[0] - p[0], q[1] - p[1]) for q in others if q != p]
    if len(d) <= 1:
        return True
    import functools

    def cmp(a, b):
        ha = 0 if (a[1] > 0 or (a[1] == 0 and a[0] > 0)) else 1
        hb = 0 if (b[1] > 0 or (b[1] == 0 and b[0] > 0)) else 1
        if ha != hb:
            return ha - hb
        cr = a[0] * b[1] - a[1] * b[0]
        if cr != 0:
            return -1 if cr > 0 else 1
        return -1 if a[0] * a[0] + a[1] * a[1] < b[0] * b[0] + b[1] * b[1] else 1

    d.sort(key=functools.cmp_to_key(cmp))
    for i in range(len(d)):
        u, v = d[i], d[(i + 1) % len(d)]
        gap_ge_pi = (u[0] * v[1] - u[1] * v[0] < 0) or \
                    (u[0] * v[1] - u[1] * v[0] == 0 and u[0] * v[0] + u[1] * v[1] < 0)
        if gap_ge_pi:
            return True
    return False


def hull_vertices(pts):
    """Ordered extreme points (ccw, exact) via the angular-gap test -- a different method than the
    header's monotone chain."""
    import functools
    uniq = sorted(set(pts))
    if len(uniq) <= 2:
        return uniq
    if all(cross(uniq[0], uniq[1], q) == 0 for q in uniq[2:]):
        return [uniq[0], uniq[-1]]                 # all collinear: the segment's endpoints
    ext = [q for q in uniq if is_extreme(q, uniq)]
    if len(ext) < 3:
        return ext
    n = len(ext)
    cx = Fraction(sum(q[0] for q in ext), n)
    cy = Fraction(sum(q[1] for q in ext), n)

    def cmp(a, b):
        ax, ay = a[0] - cx, a[1] - cy
        bx, by = b[0] - cx, b[1] - cy
        ha = 0 if (ay > 0 or (ay == 0 and ax > 0)) else 1
        hb = 0 if (by > 0 or (by == 0 and bx > 0)) else 1
        if ha != hb:
            return ha - hb
        cr = ax * by - ay * bx
        if cr != 0:
            return -1 if cr > 0 else 1
        return -1 if ax * ax + ay * ay < bx * bx + by * by else 1

    ext.sort(key=functools.cmp_to_key(cmp))
    return ext


def hull_area2_oracle(pts):
    ext = hull_vertices(pts)
    if len(ext) < 3:
        return 0
    n = len(ext)
    s2 = abs(sum(ext[i][0] * ext[(i + 1) % n][1] - ext[(i + 1) % n][0] * ext[i][1] for i in range(n)))
    assert s2 * 1 == int(s2), "area2 must be integral"
    return int(s2)


def line_solve(rows):
    """Two rows a*x+b*y=c. Returns ((x,y) or None, is_consistent_when_parallel)."""
    (a1, b1, c1), (a2, b2, c2) = rows
    det = a1 * b2 - a2 * b1
    if det != 0:
        return (Fraction(c1 * b2 - c2 * b1, det), Fraction(a1 * c2 - a2 * c1, det)), False
    consistent = (a1 * c2 - a2 * c1) == 0 and (b1 * c2 - b2 * c1) == 0
    return None, consistent


def bisector_rows(p, q):
    return (2 * (q[0] - p[0]), 2 * (q[1] - p[1]),
            q[0] ** 2 + q[1] ** 2 - p[0] ** 2 - p[1] ** 2)


def line_rows(p, q):
    dx, dy = q[0] - p[0], q[1] - p[1]
    return (dy, -dx, dy * p[0] - dx * p[1])


POOLS = {
    "tiny": None,
    "small": None,
    "grid": [-2, -1, 0, 1, 2],
    "huge": [-10**9, 10**9, -10**9 + 1, 10**9 - 1, 0, 1, -1, 1 << 29, (1 << 30) - 1, -(1 << 30)],
    "bigrand": None,
}


def gen_point(rng, kind):
    if kind == "tiny":
        return (rng.randint(-3, 3), rng.randint(-3, 3))
    if kind == "small":
        return (rng.randint(-8, 8), rng.randint(-8, 8))
    if kind == "grid":
        return (rng.choice(POOLS[kind]), rng.choice(POOLS[kind]))
    if kind == "huge":
        return (rng.choice(POOLS[kind]), rng.choice(POOLS[kind]))
    return (rng.randint(-10**9, 10**9), rng.randint(-10**9, 10**9))


def build_cases(rng, scale):
    cases, meta = [], []
    for kind in ["tiny", "small", "grid", "huge", "bigrand"]:
        w = 1 if kind == "bigrand" else 2
        for _ in range(w * scale):
            a, b = gen_point(rng, kind), gen_point(rng, kind)
            c, d = gen_point(rng, kind), gen_point(rng, kind)
            if rng.random() < 0.35:
                c = rng.choice([a, b])
                if rng.random() < 0.5:
                    d = gen_point(rng, kind)
                else:
                    k = rng.choice([-2, -1, 2, 3])
                    d = (a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1]))
            if kind in ("tiny", "small", "grid") and rng.random() < 0.2:
                b = a
            cases.append("1 %d %d %d %d %d %d %d %d" % (a + b + c + d))
            meta.append(("seg", (a, b, c, d)))
        for _ in range(w * scale // 2 + 1):
            n = rng.randint(1, 7)
            cx, cy = gen_point(rng, kind)
            pts = []
            for _ in range(n):
                dx, dy = gen_point(rng, kind)
                if (dx, dy) == (0, 0):
                    dx = 1
                pts.append((cx + dx, cy + dy))
            q = gen_point(rng, kind)
            cases.append("2 %d %s %d %d" % (n, " ".join("%d %d" % t for t in pts), q[0], q[1]))
            meta.append(("poly", (pts, q)))
            cases.append("3 %d %s" % (n, " ".join("%d %d" % t for t in pts)))
            meta.append(("hull", pts))
            cases.append("8 %d %s" % (n, " ".join("%d %d" % t for t in pts)))
            meta.append(("hullall", pts))
            cases.append("7 %d %s" % (n, " ".join("%d %d" % t for t in pts)))
            meta.append(("area", pts))
        for _ in range(w * scale):
            p, q = gen_point(rng, kind), gen_point(rng, kind)
            while q == p:                      # perp_bisector/line_of require two distinct points
                q = gen_point(rng, kind)
            r, s = gen_point(rng, kind), gen_point(rng, kind)
            if rng.random() < 0.3:
                k = rng.choice([1, 2, -1])
                dx, dy = q[0] - p[0], q[1] - p[1]
                r = gen_point(rng, kind)
                s = (r[0] + k * dx, r[1] + k * dy)
                if s == r:
                    s = (r[0] + dx, r[1] + dy)
            while s == r:
                s = gen_point(rng, kind)
            for op in (4, 5):
                cases.append("%d %d %d %d %d %d %d %d %d"
                             % (op, p[0], p[1], q[0], q[1], r[0], r[1], s[0], s[1]))
                meta.append(("bis" if op == 4 else "line", (p, q, r, s)))
        for _ in range(w * scale // 4 + 1):          # all-collinear and duplicate-heavy hull input
            n = rng.randint(2, 7)
            base = gen_point(rng, kind)
            step = gen_point(rng, kind)
            pts = []
            for _ in range(n):
                k = rng.randint(-3, 3)
                pts.append((base[0] + k * step[0], base[1] + k * step[1]))
            if rng.random() < 0.4:
                pts.append(pts[0])
            for op in (3, 8):
                cases.append("%d %d %s" % (op, len(pts), " ".join("%d %d" % t for t in pts)))
                meta.append(("hull" if op == 3 else "hullall", pts))
        for _ in range(w * scale // 2 + 1):
            n = rng.randint(1, 7)
            pts = [gen_point(rng, kind) for _ in range(n)]
            cases.append("6 %d %s" % (n, " ".join("%d %d" % t for t in pts)))
            meta.append(("polar", pts))
    return cases, meta


def half(t):
    return 0 if (t[1] > 0 or (t[1] == 0 and t[0] > 0)) else 1


def check_one(kind, data, got):
    """Returns (ok, why)."""
    if kind == "seg":
        exp = seg_int_oracle(*data)
        return got == [str(exp)], "%s vs %d" % (got, exp)
    if kind == "poly":
        pts, q = data
        exp = in_poly_oracle(pts, q)
        return got == [str(exp)], "%s vs %d  (poly %s, q %s)" % (got, exp, pts, q)
    if kind == "area":
        pts = data
        exp = sum(pts[i][0] * pts[(i + 1) % len(pts)][1] - pts[(i + 1) % len(pts)][0] * pts[i][1]
                  for i in range(len(pts)))
        return got == [str(exp)], "%s vs %d" % (got, exp)
    if kind == "hull":
        pts = data
        k = int(got[0])
        h = [(int(got[1 + 2 * i]), int(got[2 + 2 * i])) for i in range(k)]
        area = int(got[1 + 2 * k])
        expa = hull_area2_oracle(pts)
        if area != expa:
            return False, "area %d vs %d  (hull %s, pts %s)" % (area, expa, h, pts)
        if k >= 3:
            for i in range(k):
                if cross(h[i], h[(i + 1) % k], h[(i + 2) % k]) <= 0:
                    return False, "hull not strictly convex at %d: %s" % (i, h)
        for q in pts:
            if in_poly_oracle(h, q) == 0:
                return False, "input point %s outside hull %s" % (q, h)
        return True, ""
    if kind == "hullall":
        pts = data
        k = int(got[0])
        h = [(int(got[1 + 2 * i]), int(got[2 + 2 * i])) for i in range(k)]
        if len(set(h)) != k:
            return False, "duplicated vertices: %s" % (h,)
        hv = hull_vertices(pts)
        want = set(q for q in set(pts) if in_poly_oracle(hv, q) == 2)
        if set(h) != want:
            return False, "vertex set %s != boundary set %s" % (sorted(set(h)), sorted(want))
        for i in range(k):
            if cross(h[i], h[(i + 1) % k], h[(i + 2) % k]) < 0:
                return False, "not ccw/convex at %d: %s" % (i, h)
        return True, ""
    if kind in ("bis", "line"):
        p, q, r, s = data
        if p == q or r == s:
            return True, ""
        rows = bisector_rows if kind == "bis" else line_rows
        pt, consistent = line_solve([rows(p, q), rows(r, s)])
        if pt is None:
            exp = ["0", "1" if consistent else "0"]
            return got == exp, "%s vs %s" % (got, exp)
        ok = (got[0] == "1" and got[4] == "0"
              and Fraction(int(got[1]), int(got[3])) == pt[0]
              and Fraction(int(got[2]), int(got[3])) == pt[1])
        return ok, "%s vs %s" % (got, pt)
    if kind == "polar":
        pts = data
        gp = [(int(got[2 * i]), int(got[2 * i + 1])) for i in range(len(got) // 2)]
        if sorted(gp) != sorted(pts):
            return False, "not a permutation: %s -> %s" % (pts, gp)
        for i in range(len(gp) - 1):
            a, b = gp[i], gp[i + 1]
            if half(a) > half(b):
                return False, "half order at %d: %s before %s" % (i, a, b)
            if half(a) == half(b):
                cr = a[0] * b[1] - a[1] * b[0]
                if cr < 0:
                    return False, "angle order at %d: %s before %s" % (i, a, b)
                if cr == 0 and a[0] ** 2 + a[1] ** 2 > b[0] ** 2 + b[1] ** 2:
                    return False, "distance tie-break at %d: %s before %s" % (i, a, b)
        return True, ""
    raise ValueError(kind)


def main():
    binary = sys.argv[1]
    scale = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    rng = random.Random(12345)
    cases, meta = build_cases(rng, scale)
    proc = subprocess.run([binary], input="%d\n%s\n" % (len(cases), "\n".join(cases)),
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit("binary rc=%d\n%s" % (proc.returncode, proc.stderr[-1500:]))
    out = [ln.split() for ln in proc.stdout.strip().split("\n")]
    if len(out) != len(cases):
        raise SystemExit("printed %d lines for %d cases" % (len(out), len(cases)))
    bad, first = {}, []
    for (kind, data), got in zip(meta, out):
        ok, why = check_one(kind, data, got)
        if not ok:
            bad[kind] = bad.get(kind, 0) + 1
            if len(first) < 6:
                first.append((kind, data, why))
    per = {}
    for kind, _ in meta:
        per[kind] = per.get(kind, 0) + 1
    print("cases: %d   by op: %s" % (len(cases), per))
    print("mismatches:", bad if bad else "0 (every op clean)")
    for f in first:
        print("  FAIL", f[0], f[2], "| case:", f[1])
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
