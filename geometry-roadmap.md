# Geometry: what to study before we put it in the library

`geo.hpp` has the exact-integer core. Everything below is **not** in the library yet, on purpose: it is
the list we agreed to add one topic at a time, after you have seen what each object is. Nothing here is
needed to solve ABC-style geometry; these are the ICPC primitives.

Read a row as: **what the object is** → **the problem shape that needs it** → **the idea** → **size and
exactness** → **the trap**. Practice problems are AOJ CGL tasks (public, with samples) unless noted.

---

## Tier 1 — the three we agreed on next

### 1. Polygon cut by a line (`convex_cut`)
**What it is.** You have a convex polygon and a line. The line slices it in two, and you keep the piece
on one side. The result is again a convex polygon (possibly empty, possibly the original one, possibly a
single point/edge when the line grazes a vertex).

**Problem shape.** "The visible part of a field", "the region of a convex shape above `y = ax + b`",
"intersect a convex polygon with a half-plane", and it is the inner loop of convex polygon intersection,
half-plane intersection and linear-programming style queries. Also the tool for clipping: cut, cut, cut.

**Idea (Sutherland–Hodgman, one line).** Walk the edges in order. For each edge `p → q` decide
`side(p) = orient` relative to the cutting line: if `p` is inside, keep `p`; if the sides of `p` and `q`
differ, keep the exact crossing point too. That is one pass, O(n), no geometry library needed beyond
`line_inter` (which you already have, exactly).

**Size / exactness.** ~20 lines. **Exact**: the crossing point is a rational point, so keep it as a
`QPt`/fraction pair, or scale everything by the denominator — the whole cut can be done in integers if
you keep `(num_x, num_y, den)` triples, which is why it belongs in this file rather than the `ld` one.

**Trap.** An edge lying exactly *on* the cutting line must not be duplicated when you re-add the
crossing points (test `orient == 0` first and copy the endpoints, don't compute an intersection), and a
vertex exactly on the line must be counted as inside exactly once. Both are the "which side is 0 on"
case, i.e. the same trap as `in_poly`'s half-open convention.

**Practice.** AOJ CGL_4_C (Convex Cut) — the sample already shows why the sign convention matters.

### 2. The circle core
Four routines that always travel together:

- **circumcircle** — the unique circle through three non-collinear points (its centre is where the two
  perpendicular bisectors meet, i.e. exactly your `line_inter` on two `perp_bisector`s). Used by
  "smallest circle covering 3 points", triangulation, Delaunay-ish code, and any "equal distance to three
  points" statement. ~10 lines, exact if you keep rationals.
- **circle ∩ line** — the 0/1/2 points where a line meets a circle. Used by tangents, by "is this
  segment inside the circle", by reflections on a circle. **Counts are exact** (compare the distance from
  the centre to the line, squared, against r²); the two points themselves need a square root → `long
  double`. ~15 lines.
- **circle ∩ circle** — same story: the 0/1/2/two-circle-coincide classification is exact (compare
  squared distances against (r₁±r₂)²), the intersection points need a square root. ~15 lines.
- **tangents from a point to a circle** — the two lines through `P` touching the circle (0, 1 or 2 of
  them, depending on whether `P` is outside/on/inside). Used by "shortest path touching a wall",
  "visibility of a disc". ~15 lines, `long double`.

**Why together.** Every circle problem is a chain of these four plus `orient`; having them separate
pieces means you spend contest time re-deriving square-root formulas under pressure.

**Trap.** The "which case am I in" comparisons are on *squared* quantities and must not be done in
floating point with `eps` if the inputs are integers — do the decision exactly, then take the square
root only to *produce* the answer point. Second trap: the two intersection points have an arbitrary
order; never assume "first is left of second".

**Practice.** AOJ CGL_7_A..7_I (the whole circle chapter: tangent, two circles' common tangent,
intersection points, "circle and points", "smallest enclosing circle", and the classic
"crossing-points/area" ones).

### 3. Rotating calipers (diameter, width, and friends)
**What it is.** For a **convex polygon**, the fastest pair of points (the *diameter*: max distance
between two vertices) and the smallest strip containing it (the *width*). "Calipers" is the picture: two
parallel lines touching the polygon, rotated together around it.

**Problem shape.** "Maximum distance between two points of a set" (convex hull, then calipers),
"minimum width / thinnest direction", "largest triangle inscribed in a convex polygon", "minimum-area
rectangle around a set" (all variants of the same sweep).

**Idea.** Put two "fingers" on the hull and advance the one that is currently further from the other
finger's line; the antipodal pairs visited are O(n) instead of O(n²), because the distance function is
unimodal along the hull. In code: for each `i`, advance `j` while `area2(h[i], h[i+1], h[j+1]) >
area2(h[i], h[i+1], h[j])`, comparing **cross products** — not distances, so no square roots (compare
squared distances only when you finally take the max).

**Size / exactness.** ~25 lines. **Exact** with `__int128` distances; the width needs one comparison of
cross products per step, also exact.

**Trap.** The comparison `area(i,i+1,j+1) > area(i,i+1,j)` must be strict, and `j` must wrap modulo n;
a plateau (equal areas) means parallel edges and will make both calipers advance — handle it by taking
`max` at both ends, not by breaking the loop. Standard bug: forgetting that the hull must be *strictly*
convex (no collinear points) or `j` stops making progress.

**Practice.** AOJ CGL_4_B (Diameter of a Convex Polygon) — a brute force on a random hull is the
correct reference to stress it against, which is exactly how the AOJ pass of `geo.hpp` verified it.

---

## Tier 2 — cheap and frequent

### 4. `in_convex` in O(log n) + `is_convex`
**What it is.** Point-in-polygon when the polygon is convex: instead of scanning all edges, binary
search the angular position of the query point between `p[0]` and the others, then check one or two
triangles. `is_convex` says whether a given polygon is convex and in which orientation (sum of the signs
of `orient` over consecutive triples).
**Why.** "10⁵ points, 10⁵ convex query polygons" turns an O(nm) into O(m log n).
**Idea.** Fan triangulation from `p[0]`: find `i` with `orient(p[0], p[i], q) >= 0 >= orient(p[0],
p[i+1], q)` by binary search on the angle, then test `q` against the single edge `p[i], p[i+1]`.
**Size / exactness.** ~20 lines, exact.
**Trap.** The fan is only valid because the polygon is convex *and* its vertices are consecutive —
so `is_convex` must be run first (and it is the thing that tells you the orientation). Points on the
`p[0]` ray are the degenerate case: binary search must be set up so that a point collinear with `p[0]`
lands on one side deterministically.

### 5. Minimum enclosing circle (MEC)
**What it is.** The smallest circle containing a set of points. Always determined by 2 points
(diameter) or 3 points (circumcircle).
**Idea.** Randomised incremental (Welzl's algorithm, or the "shuffle + fix" form): add points one at a
time, and when a point falls outside the current circle, rebuild the circle through it and one/two
previous points. Expected O(n).
**Size / exactness.** ~30 lines, `long double` (needs sqrt). Counts are not the answer here, the circle
is, so floating point is unavoidable.
**Trap.** Forgetting to **shuffle** (adversarial input makes it O(n³)), and the `eps` in "outside the
circle" — too tight and you loop forever on cocircular points, too loose and you return a circle that
does not contain everything. The standard fix is to only break on `dist2 > r2 * (1 + 1e-12)`.

### 6. Closest pair of points
**What it is.** The two nearest points in a set.
**Idea.** Sort by x, divide and conquer, and while merging only compare points within the current best
distance in the strip around the split line — O(n log n). Or use a sweep with a `set` ordered by y.
**Size / exactness.** ~30 lines, exact if you compare **squared** distances in `__int128` and only take
a square root at the very end (or never — most problems want the squared value or the pair).
**Trap.** The strip comparison must use the current best *squared* distance; mixing `d` and `d²` is the
classic bug, and it is silent.

### 7. Half-plane intersection
**What it is.** The region satisfying `a_i·x + b_i·y + c_i >= 0` for all i — a convex polygon (possibly
empty/unbounded). Feed it the perpendicular bisectors of a Voronoi diagram and you get a Voronoi cell.
**Idea.** Sort the half-planes by the angle of their boundary lines, add them one by one to a deque,
popping from both ends while the new plane makes the current front/back corner infeasible. Like the
convex hull trick, but in 2D.
**Size / exactness.** ~55 lines, **`long double` + eps** — the only item in this document that nobody
makes exact (Boboge's own header says "only works for double and long double").
**Trap.** Parallel/duplicate planes (same direction) must be merged, keeping the most restrictive one;
and the eps in the "is this corner outside" test. This is the piece of geometry most likely to be
subtly wrong, so stress it against a brute force on small integer planes where the answer polygon can be
computed with `Fraction`.

---

## Tier 3 — real but rare

- **Circle ∩ polygon area / polygon ∪ polygon area**: integrate the circle's area over the polygon's
  edges (area under an arc + triangle areas). ~40–50 lines, `long double`, epsilon-sensitive. Only worth
  it if a past problem of the type has ever cost you a contest.
- **Minkowski sum**: the polygon of all `a + b`, `a ∈ A, b ∈ B`. Exact and short (~30 lines: merge the
  two convex polygons' edge vectors by angle) once both inputs are convex hulls. Used by
  "is there a translation putting A inside B", "distance between two convex polygons".
- **Extreme point / hull tangents**: the vertex of a convex polygon maximising a linear function, and the
  two tangent lines from an external point. O(log n) with a binary search, but the code is fiddly
  (~35 lines) and an O(n) scan is 6 lines and fast enough below 10⁵ queries. Ship the scan; add the
  binary search only when a problem needs it.

## Not worth shipping
3D hull, Delaunay triangulation, kd-tree, Manhattan MST, Apollonius' problem (circle tangent to three
circles), *common* tangents of two circles, convex layers, sweep-line counting (CGL_6_A). Each is a
one-in-a-few-hundreds problem, and when it appears the input is usually small enough for brute force.

---

## Glossary (the words used above)

- **Half-plane**: everything on one side of a line, including the line. `a·x + b·y + c >= 0`.
- **Convex polygon**: all internal angles ≤ 180°; equivalently every `orient(p[i-1], p[i], p[i+1])` has
  the same sign. "Strictly convex" also forbids three consecutive collinear points.
- **Circumcircle / incircle**: the circle through the three vertices / tangent to the three sides.
- **Tangent**: a line touching a curve at exactly one point.
- **Antipodal pair**: two vertices of a convex polygon with parallel supporting lines through them.
- **Sutherland–Hodgman**: the clip-a-polygon-against-a-half-plane walk described in item 1.
- **Welzl**: the randomised incremental algorithm for the minimum enclosing circle/disc.
- **eps**: the tolerance in a floating-point comparison. `1e-9` on 10⁹-sized coordinates is *larger than
  the rounding error of the inputs themselves* — that is why the exact core has none.
- **`QPt`**: the exact rational point `(x/d, y/d)` that `geo.hpp` returns from `line_inter`; no
  floating point, so two crossings that should be equal compare equal.

## Suggested order
1. **convex cut** (you already have every ingredient: `orient` + `line_inter` + rational points),
2. **rotating calipers** (needs a strict hull, which `convex_hull` gives you; the AOJ CGL_4_B sample is
   one screen long),
3. **circle core**, in the order circle∩line → circle∩circle → circumcircle → tangents,
4. `in_convex`/`is_convex` (a 15-minute item, but it unlocks the "many convex queries" family),
5. MEC and closest pair (both are "shuffle/sort + one sweep"),
6. half-plane intersection last — it is the one that needs the `ld` header and the most stress testing.
