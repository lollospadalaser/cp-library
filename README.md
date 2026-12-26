# CP library — contest edition (full reference)

**Files** — one file per topic, and the fastest version is also the only version: there are no `_fast`
twins (the radix-4 convolution and the exp/ln-based `pow` were both dropped as redundant). Inside a
header, a line `// ---- optional: cut from here down if you do not use it ----` marks what can be
deleted without touching the rest.

| file | fastest | what it is |
|---|---|---|
| `seg.hpp` | — | `segtree<info>`: point updates, range queries, tree binary search — 2·size array, no recursion |
| `lazy_seg.hpp` | — | `lazyseg<info, tag>`: the above plus range updates |
| `conv.hpp` | — | `conv`: convolution modulo a friendly prime (radix-2 NTT, cached twiddles) |
| `poly.hpp` | — | `poly<P>`: `+ - *`, scalar `*`, `deriv`, `integ`, `eval`, `inv`, `pow` — friendly prime |
| `poly_extra.hpp` | — | `poly_divmod`, `poly_sqrt`, `bostan_mori`: the operations a contest template rarely needs, built on `poly.hpp` |
| `xor.hpp` | — | `xor_conv(a, b)` and `wht`: XOR convolution via the Walsh-Hadamard transform |
| `poly3.hpp` | — | `poly3`: the same operations for a modulus that is not NTT-friendly (1e9+7, …) |
| `poly3_extra.hpp` | — | `p_divmod`, `p_sqrt`, `bostan_mori` for that modulus |
| `mint.hpp` | — | `mint<P>`: every `+ - * /` taken modulo the compile-time P |
| `bits.hpp` | — | `bits<N>`: fixed-size bit vector, word-wide `& \| ^ ~ << >> - +`, popcount |
| `mat.hpp` | — | `mat<N>`: fixed-size N×N matrices, O(N³) product, binary exponentiation |
| `hash.hpp` | — | `hashes`: substring hash, two prime moduli, random base drawn once per run — 44 lines, 1284 chars |
| `geo.hpp` | — | `pt`/`line`/`qpt`: exact integer 2D predicates — signs, segment intersection, hull, point-in-polygon, exact line intersection |
| `flow.hpp` | — | `dinic`: max flow, min cut, per-edge flow, capacity limit, `reset()`, optional capacity scaling — 46 code lines |
| `euler.hpp` | — | `euler`: Eulerian circuit/trail as edge ids, directed or undirected, `reset()` — 39 code lines, 677 chars |
| `dsu.hpp` | — | `dsu`: disjoint set union, union by size + path compression — 20 lines |
| `tern.hpp` | — | `tern(l, r, f)`: integer ternary search, argmin of a convex `f` on `[l, r]` |
| `spar.hpp` | — | `spar<T>`: static range-min sparse table, O(n log n) build, O(1) `prod(l, r)` on `[l, r)` — 19 lines, 383 chars |
| `lca.hpp` | — | `lca(g, r)`: Euler-tour + sparse-table LCA, O(n log n) build, O(1) `get(a, b)` |
| `xor.hpp` | — | `xor_conv` / `wht`: XOR convolution via the Walsh–Hadamard transform |
| `macros.hpp` | — | shared prelude: `rep`/`reps`/`repp`/`all`/`allr`/`pb`/`fi`/`se`/`nl`/`maxint`/`minint`/`maxll`/`minll`, `ll` and `vi`/`vvi`/`pi`/`vpi`/`vb`/`vc`/`vs` |
| `conv3.hpp` | — | `conv_arb` / `conv_ll`: any prime via three NTTs + CRT, and exact integers |
| `snippets.cpp` | — | ready-made `info`/`tag` pairs to copy: sum+add, min+add, max+add, affine, set+add |
| `example_*.cpp` | — | complete, runnable programs |
| `tests/` | — | stress tests (random ops vs a brute-force reference) and benchmarks |

**Using it:** `#include "seg.hpp"` / `#include "lazy_seg.hpp"` / `#include "mint.hpp"` (compile with
`-I <this folder>`), or paste the file contents into your contest file. C++17 or later. `macros.hpp`
is the only file that includes anything of the standard library (`<bits/stdc++.h>`, i.e. `CPLUS_INCLUDE_PATH`
or `-isystem ~/Desktop/Programmi/C++` on this Mac); every other header imports just `macros.hpp` and its
siblings, so a header is always one file plus the prelude.

## Segment tree (seg.hpp, lazy_seg.hpp)

Both trees use one flat `2·size` array: no recursion, half the memory of the classic recursive tree
(`4n`), and faster — measured against the recursive implementation this replaced, on the same
200 000-operation stream with identical checksums:

| | recursive (removed) | now |
|---|---|---|
| code lines (seg / lazy) | 107 / 118 | **75 / 104** |
| memory (seg / lazy) | `4n` / `4n`+`4n` | **`2·size`** / `2·size`+`2·size` |
| range sum + point update, n = q = 2·10⁵ | 27.2 ms | **11.4 ms (2.4×)** |
| — queries only | 29.1 ms | **14.7 ms (2.0×)** |
| — point updates only | 20.2 ms | **4.9 ms (4.1×)** |
| range min + point update, n = q = 2·10⁵ | 27.2 ms | **11.6 ms (2.3×)** |
| range add + range sum, n = q = 2·10⁵ | 34.6 ms | **25.1 ms (1.4×)** |
| range add + range sum, n = q = 2·10⁶ | 81.1 ms | **43.4 ms (1.9×)** |

Both implementations printed an identical transcript of every public member on the way out — the whole
`(l, r)` grid including empty and out-of-range ranges, `max_right`/`min_left` with out-of-range
arguments — with and without `-DNDEBUG`. So the swap changed the inside, not the contract.

`n` is the logical size. `size` (the padded power of two, where the leaves start) and, in the lazy
tree, `lg` are exposed as members. The `n = q = 2·10⁵` rows vary ±15 % between runs (30 ms cells);
the 2·10⁶ rows are stable.

### The idea
The tree holds your array `a[0..n-1]`. Each node covers a range of positions and stores an
`info` = the "summary" of that range (its sum, its min, ...). You never write tree code:
you fill in a few small functions and the tree calls them.
Everything is 0-based **half-open `[l, r)`** — l included, r excluded — in *every* function,
`map` included.

### The functions YOU write

#### `info::e()` — summary of an empty range
The neutral value; `prod(l, l)` returns it, and it fills unused tree slots.
- sum → `{0}` · min → `{+INF}` · max → `{−INF}` · gcd → `{0}` · concat → `{""}`

#### `info::operator+(const info& o)` — merge two adjacent ranges
`summary(left) + summary(right)`.
- sum → `{s + o.s}` · min → `{min(m, o.m)}` · concat → `{s + o.s}` (order matters)
Associative; commutativity NOT required (the left range is the left operand).

#### `tag::id()` — the do-nothing update
- add → `{0}` · multiply → `{1}` · set+add → `{has = false}`

#### `tag::compose(const tag& f, const tag& g)` — combine two pending updates
Returns the single tag that means **"apply g first, then f"**. Needed when a new update
lands on a node that already has a pending one.
- add: `{f.a + g.a}`
- affine `{m,a}`: `{f.m * g.m, f.m * g.a + f.a}`
- set+add: `if (f.has) return {true, f.v, f.a}; else return {g.has, g.v, g.a + f.a};`
(For commuting updates like add or multiply this is trivial; set makes the order matter.)

#### `info::map(const tag& f, const info& x, int l, int r)` — apply a pending update to a summary
`x` is the summary of a node covering `a[l..r)` (half-open, so the node has `r - l` elements).
- "add c": sum → `x.s + c * (r - l)` · min → `x.m + c`
- "multiply k": sum → `x.s * k`
- "set v": sum → `v * (r - l)`
The tree calls `map` when an update covers a whole node (instead of touching its elements),
and when pushing pending updates down to the children.

### Tree methods

**Building**
- `segtree(const vector<info>& a)` / `lazyseg(const vector<info>& a)` — build from your array. O(n). *required*
- `segtree(int n)` / `lazyseg(int n)` — n elements, all `e()`; fill later with `set`. O(n). *optional*

**Queries**
- `prod(l, r)` — summary of `a[l..r)`; `e()` when the range is empty. Endpoints are clamped to
  `[0, n]` first, so `l > r`, `l < 0` or `r > n` are all safe (an empty result). O(log n). *required*
- `get(p)` — `a[p]`. O(log n). *optional*
- `all_prod()` — summary of the whole array (same as `t[1]`). O(1). *optional*

**Updates**
- `set(p, x)` — `a[p] = x`. O(log n). *optional*
- `apply(l, r, f)` — apply tag `f` to every element of `[l, r)`; clamped like `prod`, and an empty
  range is a no-op. O(log n). *lazy only, required*
- `apply(p, f)` — same for a single element. O(log n). *lazy only, optional*

**Tree binary search** (predicate rules below)
- `max_right(l, f)` — largest `r` with `f(prod(l, r))` true: "first position where the predicate stops holding"; `n` if it never fails. O(log n). *optional*
- `min_left(r, f)` — mirror: smallest `l` with `f(prod(l, r))` true. O(log n). *optional*

**Internals** (the machinery — you don't touch these):
- `update(k)` — rebuild node `k` from its two children.
- `app(k, l, w, f)` — apply tag `f` to node `k`, which covers `[l, l + w)`.
- `push(k, l, w)` — send node `k`'s pending tag to its children and reset it.
- `push_path(p)` / `push_range(l, r)` / `pull_range(l, r)` — the three loops the public operations are
  built from: push the tags above a leaf or above a range, then rebuild the touched nodes.
- `t` = node summaries · `z` = pending tags · `n` = logical size · `size` = padded power of two
  (leaves live at `[size, size + n)`) · `lg` = log2(size).

Members marked *optional* can be deleted if a problem doesn't use them.

### Predicates for max_right / min_left
- no side effects; `f(info::e()) == true`;
- monotone in the direction the range grows (`max_right` grows to the right, `min_left`
  to the left): once `f` becomes false it must stay false.
  - OK: "prefix sum < X" with non-negative values.
  - NOT OK: "prefix sum < X" with negatives; lexicographic "s <= T" for `min_left`.
Example — first index where the prefix sum reaches X:
```cpp
int r2 = st.max_right(l, [&](sum x) { return x.s < X; });
```

### Conventions
- everything is 0-based half-open: `get(0)` is the first element, `prod(2, 5)` covers
  positions 2, 3, 4, `prod(0, n)` is the whole array; `map` gets half-open bounds too,
  so a node has `r - l` elements;
- only the internal node array is 1-indexed (`t[1]` = root, children `2i` / `2i+1`);
  the public API is never 1-indexed.
- ranges are clamped, not trusted: `prod`/`apply` clamp both endpoints to `[0, n]` and return `e()`
  (or do nothing) when the range ends up empty, so `prod(5, 2)`, `prod(10, 12)` and `prod(-3, 2)`
  are all safe. `max_right(l, f)` clamps `l`, `min_left(r, f)` clamps `r`.
- point indices are the caller's: `set(p)`, `get(p)`, `apply(p)` do **not** check `p` — no assert, no
  branch. Range arguments ARE clamped (`prod` clamps `l` and `r`, `max_right`/`min_left` clamp their
  argument) because that costs nothing and makes the empty-range cases correct. The bounds checks that
  used to stop the program were removed at Lollo's request: "this is useless, the point is to have short
  code not good code, I will call it with the correct parameters".
- `prod(l, l)` = `e()`;  n >= 1.

### The rules (all the tree needs to be correct)
- `+` associative; `e()` neutral (`x + e() == x`);
- `map(id(), x, l, r) == x`;
- `map(f, map(g, x, l, r), l, r) == map(compose(f, g), x, l, r)`;
- `map(f, x + y, l1, r3) == map(f, x, l1, r2) + map(f, y, r2, r3)`.

### Full example: range add + range sum (Luogu P3372)
```cpp
struct add { long long a = 0;
    static add id() { return {}; }
    static add compose(const add& f, const add& g) { return {f.a + g.a}; } };
struct sum { long long s = 0;
    static sum e() { return {}; }
    sum operator+(const sum& o) const { return {s + o.s}; }
    static sum map(const add& f, const sum& x, int l, int r) { return {x.s + f.a * (r - l)}; } };

int main() {
    ios_base::sync_with_stdio(false); cin.tie(0);
    int n, q; cin >> n >> q;
    vector<sum> a(n);
    for (auto& x : a) cin >> x.s;
    lazyseg<sum, add> st(a);
    while (q--) {
        int op, l, r; cin >> op >> l >> r; --l;
        if (op == 1) { long long c; cin >> c; st.apply(l, r, {c}); }
        else cout << st.prod(l, r).s << '\n';
    }
}
```

### Example: point additions + range max (plain tree)
`example_max.cpp` in this folder is a complete, runnable program. The essentials:

```cpp
struct mx {
    long long m = (long long)-4e18;                        // -INF
    static mx e() { return {(long long)-4e18}; }      // identity of max: max(-INF, x) = x
    mx operator+(const mx& o) const { return {std::max(m, o.m)}; }   // merge = max
};

vector<mx> a(n);
for (auto& x : a) cin >> x.m;
segtree<mx> seg(a);

seg.set(p, {seg.get(p).m + x});     // "a[p] += x": read, add, write back
seg.prod(l, r).m;                   // max of a[l..r)
```

A point addition has no dedicated method on the plain tree — it's `set(p, {get(p).m + x})`.
(With the lazy tree, the same is simply `st.apply(p, {x})`, since the tag does the adding.)

### Ready-made pairs
`sum+add`, `min+add`, `max+add`, `affine(mul,add)`, `set+add` — all in `snippets.cpp`.
Run its self-check with `clang++ -std=c++17 -DSNIPPETS_SELFTEST snippets.cpp -o s && ./s`.
The trees themselves are fuzzed against a brute-force array in `tests/` (`./stress_lazy 20` for a heavy run).
`tests/stress_edges.cpp` sweeps every `(l, r)` pair, including empty ranges and endpoints outside the
array, over n = 1..9 for both structures (52,278 checks, sanitized and -O2).

## Modular integers (mint.hpp)

`mint<P>` behaves like a normal integer, except that **every** `+ - * /` is taken modulo `P`
automatically: you never write `% P`, you never overflow, and `a / b` means "multiply by the
modular inverse of `b`". `P` is a compile-time constant — the default is 1e9+7, and you pick it
where you write the code.

```cpp
using Z = mint<>;               // the default P = 1000000007
using Z = mint<998244353>;      // any other constant
```

Then just write arithmetic:
```cpp
Z a = 5, b = 3;
a = a * b / (a + b) - 7;        // every step is taken mod P
```
Assigning an `int`/`long long` (negative, or far above `P`) is fine, `cin >> a` and `cout << a`
work, `a == b` compares residues, and `a.pow(e)` / `a.inv()` are there for exponents and inverses.

### One modulus, chosen at compile time
`P` is part of the type, and that is exactly what makes the arithmetic fast: the compiler turns
`% P` into a multiply and a shift (2.47 ns per multiply, against 3.64 ns for a plain 64-bit `%`
whose modulus is only known at runtime). A runtime-modulus variant was built and measured too, and
then removed on request: 15% slower per multiply, plus a 128-bit reduction and global mutable
state. So a modulus that arrives in the input is not supported here — ask if a problem needs it.

### Members
- `Z(v)` — build from `int`/`long long`; negatives and out-of-range values are normalized. *required*
- `a.val()`, `(int)a` — the residue in `[0, P)`. `(int)a` is explicit. *optional*
- `Z::raw(v)` — no normalization, `v` must already be in `[0, P)`. *optional*
- `Z::mod()` — the modulus. *optional*
- `a.pow(e)` — `e >= 0`; a negative `e` gives the inverse power. O(log e). *optional*
- `a.inv()` — modular inverse. O(log P). *optional*
- `+= -= *= /= -a ==  !=` and the binary `+ - * /`. *required*
- `cin >> a`, `cout << a`. *optional*

### Rules and limits
- `1 <= P <= 2^31 - 1`, enforced at compile time. The ceiling is real: `+` and `-` keep residues
  below `2P`, which has to fit in 32 bits. 1e9+7, 998244353, 999999937, 2147483647 are all fine.
- Everything is `constexpr`, so `constexpr mint<7> x = 3;` and `static_assert` on it work.
- `inv()` and `/` need `gcd(b, P) == 1` — guaranteed when `P` is prime, and fine for composite `P`
  as long as `b` is coprime to it. The inverse is extended Euclid: no primality test, no
  Fermat-only trap, and it is the faster of the two here (see the table). `b.inv()` with
  `gcd(b, P) != 1` trips an `assert` (with `-DNDEBUG` it silently returns garbage — never divide
  by a non-invertible value).
- Plain 64-bit arithmetic only: no `__int128`, so it compiles with every C++17 compiler, including
  the old 32-bit ones on Codeforces.
- `mint<1>` is legal: everything is 0.
- Plain `int` arithmetic is not delayed: `mint<7>(1 / 3)` is `mint<7>(0)`, so write
  `mint<7>(1) / 3`. Same for `mint<11>(a * b)` with two `int`s — write `Z(a) * b`.
- Assigning from `long long` always works (`Z(1e18)`, `Z(-1e18)`), including `INT64_MIN`.

### Speed
Measured on this Mac (clang++ -O2, arm64; reproduce with `tests/bench_mod.cpp`):

| operation | `mint<1000000007>` | plain `ull % mod` |
|---|---|---|
| add | 0.72 ns | — |
| sub | 0.71 ns | — |
| mul | 2.47 ns | 3.64 ns |
| `/` (one inverse) | 52 ns | — |

A contest-sized mix (2e6 multiplies + 2e5 inverses) costs 15 ms — never your bottleneck. The inverse
is extended Euclid because it measured faster than Fermat's little theorem on this machine (52 ns vs
61 ns) and it also works for composite moduli. Montgomery multiplication was measured too (1.98 ns
per multiply) but needs a conversion in and out of Montgomery form (2.8 ns each) plus one extra
inverse at setup, so it is not shipped.

### Example: binomial coefficients
```cpp
using Z = mint<>;
vector<Z> fac(n + 1), ifac(n + 1);
fac[0] = 1;
for (int i = 1; i <= n; i++) fac[i] = fac[i - 1] * i;
ifac[n] = fac[n].inv();                        // one inverse, then walk back down
for (int i = n; i > 0; i--) ifac[i - 1] = ifac[i] * i;
auto C = [&](int a, int b) { return (b < 0 || b > a) ? Z(0) : fac[a] * ifac[b] * ifac[a - b]; };
```

`example_mod.cpp` in this folder is a complete, runnable program built this way.

### Tests
- `./stress_mod 20` — random op sequences on 11 compile-time moduli, from 1 up to 2147483647, prime
  and composite, checked against an independent 128-bit reference: `+ - * / pow inv -a ==` including
  `inv == pow(-1)`, constructor normalization of extreme inputs (`INT64_MIN`, ±3e9), `cin`/`cout`
  round trips, and inversion against brute force for small moduli. Scale 20 is the heavy run.
- `./bench_mod` — the table above.

## Matrices (mat.hpp)

`mat<N>` is a fixed-size N×N matrix with O(N³) multiplication and binary exponentiation. You pick the
size once, where you write it.

```cpp
mat<2> F;                                      // 2x2, elements are mint<> (mod 1e9+7)
F[0][0] = F[0][1] = F[1][0] = 1;
cout << F.pow(n)[0][1];                        // F^n in O(N^3 log n)
mat<2> A = mat<2>::id();                       // identity
A = A * B;   A *= B;   A = B.tran();   A = A + B;
mat<3, mint<998244353>> G;                     // any size, any modular type
mat<3, long long> H;                           // or any other element type
```

### Members
- `m[i][j]` — the elements; `a[i][j]` always works, `m[i][j]` needs the optional `operator[]`.
- `mat<N>::id()` — the identity matrix. *required*
- `A * B`, `A *= B` — matrix product, O(N³). *required*
- `A.pow(e)` — `A^e` by binary exponentiation; `A.pow(0)` is the identity. O(N³ log e). *required*
- `A + B`, `A - B`, `A.tran()` — *optional*

### Why the size is a template parameter
Measured on this machine (clang++ -O2, arm64; reproduce with `tests/bench_mat.cpp`), nanoseconds per
matrix multiply:

| N | `mat<N>` | runtime-size `vector<Z>` | same, reusing the output |
|---|---|---|---|
| 2 | 3.4 | 14.3 | 9.4 |
| 3 | 12.0 | 26.1 | 17.1 |
| 4 | 23.3 | 38.8 | 34.8 |
| 8 | 189 | 218 | 256 |
| 16 | 1596 | 1551 | 2098 |

A compile-time size is 4× faster than a runtime-sized matrix at N=2, 2.2× at N=3 and still faster at
N=8; the two only meet around N=16, which is not a size you exponentiate by hand. So the header ships
the fixed-size version only — it is also the shortest. If a size really does come from the input, use
`mat<MAX>` and touch only the first n rows and columns.

Also measured: hand-unrolling the 2×2 case gains nothing over what the compiler already emits, so it
is not worth the code. (An earlier version of this note claimed that `Z a[MAX][MAX]` used with a
runtime n was 8× slower at 2×2 because the row stride is MAX. That was wrong and does not reproduce:
the slowdown came from zero-initialising the whole MAX×MAX storage on every multiply, not from the
stride.)

### Example: Fibonacci in O(log n) (`example_mat.cpp`)
```cpp
mat<2> F;  F[0][0] = 1, F[0][1] = 1, F[1][0] = 1;
cout << F.pow(n - 1)[0][0];                    // F(n) mod 1e9+7, n up to 1e18, 0.32 us per query
```
Checked against an independent fast-doubling computation: F(10^18) = 209783453, F(100) = 687995182.

### Tests
- `./stress_mat 20` — random op sequences for N = 1..8 over four moduli (1e9+7, 998244353, a composite
  one, and 1) against an independent 128-bit reference, plus the power laws (`A^a · A^b = A^(a+b)`,
  `A^2a = (A^a)²`), the identity, transpose, and `mat<3, long long>` for the generic element type.
- `./bench_mat` — the table above and one `A.pow(10^18)` per size.

## Bit vectors (bits.hpp)

`bits<N>` is a fixed-size bit vector of N bits, stored in 64-bit words. You pick N where you write the
code; for a size that comes from the input use `bits<MAX>` and touch only the first m bits. Every
operator runs over whole words, so one `&` costs N/64 machine operations instead of N.

```cpp
bits<1001> a, b;
a.set(3);  a.reset(3);  a.flip(0);  if (a[3]) ...        // single bits
a.count();  a.any();  a.none();  a.full();               // popcount and friends
a | b;  a & b;  a ^ b;  ~a;  a << 3;  a >> 3;  a - b;  a + b;
a |= b;  a &= b;  a ^= b;  a -= b;  a += b;  a <<= 1;    // in-place forms
a.find_first();  a.find_next(i);  a.to_string();  a == b;
```

### Members
- `a[i]`, `a.test(i)` — read one bit. *`[]` optional*
- `a.set(i)`, `a.reset(i)`, `a.flip(i)` — write one bit; without an argument they act on all N bits.
- `a.count()`, `a.any()`, `a.none()`, `a.full()` — popcount and predicates. It is `full()`, not
  `all()`: `macros.hpp` defines `all(x)` as a function-like macro, so a member with that name could
  never be called.
- `| & ^ ~ << >>` and `-` / `+` — the last two propagate borrow and carry across words, which is the
  operation `std::bitset` does not have. `| |= & &= ^ ^= -= += <<= >>=` all present.
- `a.trim(m)` — keep only the first m bits (needed when `N` is larger than the vector you actually
  use; the addition form below needs it after every step).
- `a.find_first()`, `a.find_next(i)` — next set bit, or N if there is none. *optional*
- `a.to_string()`, `a == b`, `a != b`, `bits<N>(string)` — *optional*
- `a.w[i]` — the raw words are public, for hand-written loops.

`~`, `<<` and `>>` are masked to N bits, so `count()` is never fooled by stray high bits and
`a << N` is empty. Bit indices are not checked, like the point operations of the segment trees — an index outside `[0, N)`
is the caller's bug.

### What it is for: the bit-parallel LCS
The classic use is LCS in O(nm/64). Keep one bit vector `S`; for each character of `a`
(Allison–Dix, the formulation in the papers and in every CP library):

```cpp
bits<MAXM> match[26], S;                       // match[c]: bit j set iff b[j] == c
for (int j = 0; j < m; j++) match[b[j] - 'a'].set(j);
for (char c : a) {
    bits<MAXM> X = match[c - 'a'] | S;
    bits<MAXM> Y = S << 1;  Y.set(0);
    S = X & ~(X - Y);                          // needs the word-wide subtraction
}
cout << S.count();                             // the LCS length
```

There is a second published formulation (Crochemore et al., and Hyyrö's 4-operation version) that
uses addition instead — the answer is `m - count(V)`:

```cpp
bits<MAXM> V;  V.set();  V.trim(m);            // V starts as m ones
for (char c : a) {
    bits<MAXM> U = V & match[c - 'a'];
    V = (V + U) | (V - U);
    V.trim(m);                                 // V + U carries out of bit m-1: cut it back
}
```

The subtraction form masks itself (`X - Y` only ever produces bits below m), so `bits<MAXM>` with
`m < MAXM` is safe as is. The addition form is **not** self-masking: without `trim(m)` the carry out
of bit `m-1` stays in the vector and inflates the popcount — that is a silent wrong answer, and it is
the one pitfall worth remembering here.

Measured here (`tests/bench_bits.cpp`, alphabet 4, best of 3, `-O2`, clang 21, M5):

| n = m | plain O(nm) DP | sub form | add form | fused loop | `std::bitset` |
|---|---|---|---|---|---|
| 256 | 0.101 ms | **0.002 ms (41×)** | 0.002 ms (45×) | 0.002 ms (43×) | 0.287 ms |
| 512 | 0.361 ms | **0.005 ms (77×)** | 0.004 ms (89×) | 0.005 ms (68×) | 1.169 ms |
| 1000 | 1.079 ms | **0.011 ms (95×)** | 0.013 ms (82×) | 0.017 ms (64×) | 3.735 ms |
| 100000 | not runnable (10¹⁰ cells) | 204 ms | 213 ms | **93 ms** | 24 945 ms |

So: at contest sizes the operator version is already ~90× the DP, and `std::bitset` is 3–4× *worse*
than the DP because it has no `-` and the subtraction has to be done bit by bit.

The "fused loop" column is the reason the words are public. At n = 10⁵ one pass over memory beats
four passes, so fusing all four operations into a single word loop is **2.2×** the operator version
(93 vs 204 ms):

```cpp
constexpr int W = bits<MAXN>::W;
bits<MAXN> R;
unsigned long long borrow = 0, carry = 0;
for (int i = 0; i < W; i++) {
    unsigned long long v = V.w[i], u = v & M.w[i];          // U = V & match
    unsigned long long s = v + u, p = s + carry;            // V + U
    carry  = (ull)(s < v) | (ull)(p < s);
    unsigned long long d = v - u, q = d - borrow;           // V - U
    borrow = (ull)(d > v) | (ull)(q > d);
    R.w[i] = p | q;
}
R.w[W - 1] &= bits<MAXN>::LAST;  R.trim(m);  V = R;
```

At n ≈ 1000 (16 words) the fused version is *slower* (0.017 vs 0.011 ms): everything already fits in
L1 and the extra registers only cost. Use it when the vector is long, not by default.

Per operation at N = 100000 (1563 words, ~0.30 ns per word): `&` 462 · `|` 469 · `^` 472 · `~` 399 ·
`<<1` 664 · `-` 941 · `count` 171 ns. The borrow is the compare form (`s = x - y; d = s - borrow;
borrow = (x < y) | (s < borrow)`), measured 1.4× faster than `__builtin_sub_overflow` at 1563 words
and 1.8× faster at 15625 words; `+` uses the mirror image.

### Tests
- `./stress_bits 20` — every operator against `std::bitset` (an independent implementation) for
  N = 1, 2, 63, 64, 65, 127, 128, 130, 1000, 1024, 4096, `-` and `+` against a bit-serial reference,
  `trim` against a scan, the bit accessors and the two find functions against scans, and all three LCS
  formulations (sub, add, fused) against a plain DP. `stress_edges` sweeps every `(l, r)` pair including
  empty and out-of-range ones — 52 278 checks at scale 1, and `scale` repeats the sweep with new array
  contents, so `./stress_edges 20` really is 1 045 560 checks.
- `./bench_bits` — the tables above.

## Convolution (conv.hpp, conv3.hpp)

`conv(a, b)` multiplies two polynomials: `c_k = sum_j a_j * b_{k-j}`. Naive is O(nm); the NTT does it
in O(n log n) in exact modular arithmetic.

```cpp
vector<mint<998244353>> a(n), b(m);  auto c = conv(a, b);           // c.size() == n + m - 1
auto c = conv(vector<int>{1, 2, 3}, vector<int>{4, 5}, 998244353);  // 4 13 22 15
auto c = conv_arb(a, b, 1000000007);                                // any prime modulus
auto d = conv_ll(x, y);                                             // exact integers, no modulus
```

### When the transform exists
The NTT needs a primitive `2^k`-th root of unity, so `p - 1` must be divisible by `2^k` with
`2^k >= |a| + |b| - 1`:

| modulus | p − 1 | largest transform |
|---|---|---|
| 998244353 | 119 · 2²³ | 2²³ = 8 388 608 |
| 167772161 | 5 · 2²⁵ | 2²⁵ |
| 469762049 | 7 · 2²⁶ | 2²⁶ |
| 1004535809 | 479 · 2²¹ | 2²¹ |
| 754974721 | 45 · 2²⁴ | 2²⁴ |
| **1000000007** | 2 · 500000003 | **2 — impossible** |

For a hostile modulus, `conv3.hpp` runs the transform three times under 998244353, 167772161 and
469762049 and rebuilds every coefficient with CRT. Three times the work, no assumptions.

`conv_raw<MOD>` is the only path and it always transforms — the O(nm) fallback for `min(|a|,|b|) <= 60`
was removed at Lollo's request: it sped up tiny inputs by microseconds while leaving the worst case
untouched. Consequence: a modulus without enough 2-adic valuation produces garbage at *every* size now
(`conv_raw<1000000007>` on any input), and the size-vs-modulus check that used to `abort()` there is gone
too, like `conv_ll`'s coefficient-overflow check and `conv_arb`'s modulus-range check — "the point is to
have short code not good code, I will call it with the correct parameters".

### Members
- `conv<mint<P>>(a, b)` — the only entry point for a friendly prime; `P` is baked in, which is the whole
  1.7x (a compile-time modulus turns `% P` into a multiply-shift). Inputs are `mint`, so reduction is
  already done.
  There used to be a runtime `conv(a, b, mod)` that switched over the five primes and aborted otherwise —
  dropped: it only ever worked for those five, so it was a trap rather than an API. The five-prime fast
  path survives as an internal detail of `conv_arb`.
- `conv_arb(a, b, mod)` — `vector<int>`, any prime `mod <= 2e9`, friendly or not.
- `conv_ll(a, b)` — `vector<long long>`, the exact convolution. Every coefficient must fit in a
  `long long`; nothing checks that (the parameter guards were dropped on purpose), so a coefficient
  past 2^63 comes back wrapped. It is for digit arrays and small coefficients, not for
  `min(n,m) = 10^5` with values near 10^9.
- `conv_raw<MOD>(a, b)` — the bare transform pair on `vector<ui>`, if you want to reuse it.
- No small-input special case: every size goes through the transform. A lone 30x30 product costs
  ~2 µs instead of ~1 µs, which is not worth a branch in the hot path (and `poly`'s Newton steps, which
  are the only place tiny convolutions appear in bulk, measure the same either way).

### Measured
`tests/bench_conv.cpp`, best of 3, `-O2`, clang 21, M5 — convolution of two length-n arrays:

| n | 1 024 | 8 192 | 65 536 | 262 144 | 1 048 576 |
|---|---|---|---|---|---|
| `conv` | 0.052 ms | 0.509 ms | 5.84 ms | 27.3 ms | 135 ms |

There is no `_fast` twin. An ACL-style radix-4 butterfly (no bit-reversal pass) was measured at
1.33–1.82× faster on these same sizes, for 2× the length, and was dropped: one file per topic, and
the engine that ships is the one every notebook ships. (benq and Boboge each keep a single NTT too.)

And the other paths at 2¹⁸ (`conv_arb` = 3 NTTs + CRT, `conv_ll` = the same with exact output):

| path | 2¹⁶ | 2¹⁷ | 2¹⁸ |
|---|---|---|---|
| `conv` (friendly) | 2.6 ms | 4.3 ms | 11.4 ms |
| `conv_arb(1e9+7)` | 10.6 ms (4.1×) | 17.9 ms (4.2×) | 45.7 ms (4.0×) |
| `conv_ll` | 9.8 ms (3.8×) | 16.3 ms (3.8×) | 41.9 ms (3.7×) |

**The modulus must be a template parameter to go fast.** The same butterfly with a runtime modulus
measures 64.5 ms at n = 2²⁰ against 38.9 ms with the modulus baked in — 1.7×, entirely from `% mod`
becoming a multiply-shift instead of a hardware division. That is why `conv_raw` is templated and why
`conv(a, b, mod)` switches on the five common primes: a runtime modulus is supported, but you pay for
it.

### Why not an FFT
Because it fails silently. Measured on this machine with coefficients up to 10⁹: the long-double
15-bit-split FFT returns **43 202 wrong coefficients out of 2 097 151** at 2²⁰, and KACTL's `convMod`
was wrong on 5/5 seeds in one build and correct in another. `long double` is worth nothing here — on
arm64 macOS it *is* `double` (53-bit mantissa), so every "use long double for extra precision" recipe
in the literature buys exactly zero. The three-prime NTT's failure mode is an unreachable bound
instead of a data-dependent wrong answer.

### Decision problems: a zero test needs no CRT
When all you need is "is this coefficient zero" (string matching, wildcard matching), the three-prime
rebuild is wasted work. If `p1*p2 | v` and `|v| < p1*p2`, then `v = 0` — so two plain convolutions plus
`(x ≡ 0 mod p1 && x ≡ 0 mod p2)` is already exact, no garner and no third prime. Checked numerically:
2000 random convolutions with coefficients in `[-1000, 1000]`, 81 509 nonzero coefficients, **0
disagreements** against `conv_ll`.

Measured by `tests/bench_conv.cpp` (indicator arrays, n = 2·10⁵, best of 3):

| strategy | short core | radix-4 core | exact when |
|---|---|---|---|
| one prime | 17.5 ms | 11.2 ms | the true coefficient is `< p`; for a 0/1 match count that is always (count ≤ m ≤ 10⁶) |
| two primes, zero test | 36.7 ms | 25.1 ms | `\|v\| < p1·p2 = 1.67·10¹⁷` |
| `conv_ll` | 57.0 ms | 40.9 ms | always, and returns the values |

Use `conv_ll` when you need the actual coefficients (mismatch counts, "at most k" variants) or when you
would rather not reason about a bound; use the two-prime zero test when you only need a yes/no answer
and the bound is easy to state.

### Constraints worth remembering
- `conv_arb`: `|coefficient| < 3.9e25` (the CRT modulus / 2) and `|a| + |b| - 1 <= 2^23`.
- Negative inputs work everywhere; the CRT residue is mapped back into `(-total/2, total/2]` before
  the answer is reduced, otherwise every negative coefficient comes back off by `total mod mod`.
- `conv_ll`: the exact value must fit in `long long`. With values near 10⁹ that allows about 9
  coefficients; with digits 0..9 it allows a product of ~10⁵ digits.

### Tests
- `./stress_conv 20` — `conv` against a naive O(nm) `__int128` convolution at 22 sizes chosen around
  every power-of-two boundary (60/61/64/65/127/128/129/…), five primes, the `mint` path, `conv_arb`
  with negatives, `conv_ll` with negatives, empty/1×1/all-zeros/all-ones/self-convolution, and big
  integers multiplied as digit arrays and compared with schoolbook.
- `./bench_conv` — the tables above.

## XOR convolution (xor.hpp)

`c[k] = sum over x xor y == k of a[x]*b[y]` — the convolution whose index combination is **xor** instead
of `+`. Typical use: count pairs (or pick-one-from-each pairs) whose xor is a target, over a bitmask
domain of size `2^m`.

```cpp
vector<ll> c = xor_conv(a, b);   // padded to the next power of two >= |a|+|b|-1
wht(v);                          // the transform alone, in place, self-inverse up to the length
```

The Walsh–Hadamard transform diagonalises xor the way the NTT diagonalises addition, so the shape is
identical to `conv`: transform both, multiply pointwise, transform back, divide by the length — `O(n log n)`
with `n` the padded power of two. Values are `long long` and are **not** reduced: entries grow like
`sum(a)*sum(b)`, so reduce your inputs first if they are large.

Verified by `tests/stress_xor.cpp` (**203 811 checks**, ASan+UBSan clean): the transform against the O(nm)
definition, `wht(wht(a)) == n*a`, the identity element, commutativity/associativity/distributivity on
random inputs, the empty and 1×1 cases, and the textbook "count pairs by xor" against a double loop.

## Polynomials (poly.hpp, poly3.hpp)

Newton iteration on top of the convolution you already have. `poly.hpp` is a struct over `mint<P>` for
a friendly prime; `poly3.hpp` is `poly3`, the same operations for a hostile modulus (every product is
three NTTs + CRT, 3-4× slower) with the modulus as a member. Coefficient `i` is the coefficient of `x^i`.

```cpp
poly<998244353> a(5), b(1);      // a + b and a * b are convolution
auto i = a.inv(n);               // a^-1 mod x^n
auto p = a.pow(k, n);            // a^k mod x^n, k up to 1e18
auto d = a.deriv();              // also integ(), eval(x), modxk(n), trim()
auto [q, r] = poly_divmod(a, b); // poly_extra.hpp: a = b*q + r, deg r < deg b
auto s = a.sqrt(n);              // poly_extra.hpp
auto c = bostan_mori(p, q, k);   // poly_extra.hpp: [x^k] p/q, k-th term of a recurrence

poly3 z(v, 1000000007);          // hostile modulus, same methods
```

There are no free-function aliases: `poly_mul(a, b)` was `a * b`, so it is gone, and the tests keep
their own shims in `tests/poly_alias.hpp`. Everything after the `optional` marker in the headers can be
cut without touching the rest — in `poly.hpp`/`poly3.hpp` that is `inv` and `pow`; `poly_extra.hpp` and
`poly3_extra.hpp` are optional as whole files.

| operation | precondition |
|---|---|
| `inv` | `a[0] ≠ 0` |
| `divmod` | `b` not the zero polynomial |
| `sqrt` | `a[0] = 1`; for `a[0] = c²` scale: `sqrt(a) = c·sqrt(a/c²)` |
| `bostan_mori` | `q[0] ≠ 0` |

`pow(k, n)` wants `k ≥ 0` and is **binary exponentiation only**, and the accumulator starts at length 1 instead of being padded
to `n`: padding up front makes every convolution run at the full truncation length while the degree is
still tiny — for a degree-5 base, k = 20000, n = 120000 that is 19 transforms at 2¹⁸ instead of the last
two or three, 151.7 ms against 11.6 ms. It returns exactly `n` coefficients, so `pow(a, 0, n)` is `1`
followed by `n-1` zeros and you can always index up to `n-1`.

For a negative exponent write `a.inv(n).pow(-k, n)` — that is all the branch that used to live inside
`pow` did, and it cost the `a[0] ≠ 0` precondition on an operation that otherwise needs nothing.

An `exp(k·ln a)` route existed and was removed: it was 1.8–2.7× faster only for a dense base with a huge
exponent (measured: n = 2¹⁹, k = n-1, 546 ms against 1457 ms) and 11× *slower* for a short base, i.e. a
specialist for one input shape. `ln`/`exp` went with it (250 + 380 chars); `inv` stays because `divmod`,
`sqrt` and `pow(k<0)` need it.

### Measured
`tests/bench_poly.cpp`, mod 998244353, best of 3, `-O2`, M5 (shared machine, load ≈ 5 — treat as upper
bounds; relative comparisons were taken back to back in the same conditions):

| n | `inv` | `sqrt` | `pow(k=1e18)` |
|---|---|---|---|
| 1 024 | 0.17 ms | 0.42 ms | 4.1 ms |
| 16 384 | 3.3 ms | 8.4 ms | 81 ms |
| 131 072 | 35.4 ms | 88.6 ms | 898 ms |
| 524 288 | 175 ms | 435 ms | 4.5 s |

`pow(1e18)` is ~45 squarings plus ~30 products, all at the truncation length — that is the whole cost of
dropping the exp/ln shortcut for this shape.

Bostan–Mori against matrix power on the same recurrence, k = 10¹⁸:

| order d | `bostan_mori` | matrix power | speedup |
|---|---|---|---|
| 16 | 0.045 ms | 0.25 ms | 6× |
| 32 | 0.081 ms | 1.8 ms | 23× |
| 64 | 0.42 ms | 14.1 ms | **33×** |

That is the case for having it in the library: `O(d log d log k)` instead of `O(d³ log k)`.

### Tests
- `./stress_poly 20` — every operation against mathematical identities rather than against a copy of
  itself: `a·inv(a) = 1` (naive O(n²) product), `b·q + r = a` with `deg r < deg b`, `(ln a)' = a'/a`,
  `ln(exp a) = a`, `s² = a`, `pow` against repeated squaring, `bostan_mori` against a recurrence DP,
  plus `n = 1`, `n = 4095/4096`, polynomials longer than `n`, and all-zero inputs.
- `./bench_poly` — the two tables above.

## Geometry (geo.hpp)

`geo.hpp` — 2D predicates over **integer** coordinates, exact, 179 lines. Every geometric question in
contest geometry is a comparison of a *sign*, and a sign computed in `ll` silently lies: at
|coord| ≤ 10⁹ one difference-product is 4·10¹⁸ (fits), two summed are 8·10¹⁸ (barely), and anything
that squares one of those is gone. `geo.hpp` widens every product to `__int128`, so `orient() == 0`
means *exactly* zero and no epsilon appears anywhere. The documented bound is |coord| ≤ 2³¹−1, where the
widest int64 quantity (the `c` of a `perp_bisector`, 2·M²) still fits; at M = 2³¹ `line_of` overflows and
`perp_bisector`'s narrowing to `ll` truncates *silently*. Constructed points (circle intersections,
angles, distances) are a separate concern and are not in this header.

### Members

| member | meaning |
|---|---|
| `pt{x,y}`, `dot`, `cross` | `cross(u,v) = u.x·v.y − u.y·v.x`, in `__int128`; `len2()` = squared distance |
| `orient(a,b,c)` | +1 if `c` is left of `a→b`, −1 right, 0 collinear |
| `on_seg(a,b,p)` | `p` on the **closed** segment `ab`; `a == b` allowed |
| `seg_int(a,b,c,d)` | 0 disjoint, 1 proper crossing, 2 touching/overlapping |
| `line{a,b,c}` = `a·x + b·y + c = 0` | `line_of(p,q)`, `perp_bisector(p,q)`, `same_line(l,m)`, `line_sgn(l,p)` |
| `qpt{x,y,d}` | exact rational point `(x/d, y/d)`, `d > 0`, reduced — what `line_inter` returns |
| `line_inter(l,m,out)` | `false` iff the lines are parallel (identical included), else the exact meeting point |
| `area2(poly)` | signed doubled area (shoelace), positive counter-clockwise |
| `convex_hull(pts, keep_collinear=false)` | monotone chain, CCW, strictly convex, first point not repeated; all-collinear input gives the segment (both endpoints, or every distinct point when `keep_collinear`) |
| `in_poly(poly,p)` | 0 outside, 1 strictly inside, 2 on the boundary |
| `polar_sort(v)` | by angle around the origin, CCW from +x, same-ray points nearest first |

Three invariants carry the whole header:

- `cross(u,v) == 0` ⇔ `u ∥ v`; `|cross(u,v)|` = area of the parallelogram spanned by `u,v` = twice the
  triangle. So parallelism, collinearity and degeneracy are one test at degree 2 — never write
  `dot² == |u|²·|v|²` (degree 4, overflows `ll` at 4·10⁹ differences).
- A normalised `line` triple is **unique per line** (`gcd(|a|,|b|,|c|) = 1`, then sign fixed by
  `a > 0` or `a == 0 && b > 0`), so "same line" is `==` on three integers. `same_line` normalises both
  arguments itself; `line_inter` returning `false` is already the parallel case, so no caller ever
  needs to compute that gcd for a decision.
- Two lines that are not parallel always meet, so most existence questions ("is there a centre with
  these two distance equalities", "do these bisectors meet") need no case analysis at all — the
  intersection either exists or the system is singular.

`line_sgn(l,p)` is the sign of the *canonical* `a·x + b·y + c`, and normalisation fixes the global sign,
so for `l = line_of(p,q)` it equals `orient(p,q,X)` for some lines and its negative for others: it is the
half-plane test, never "left of the directed line" (that is `orient`). Using it as if it were `orient`
clips the wrong side — it cost a wrong answer on CGL_4_C during verification. `line_of`/`perp_bisector`
no longer guard `p == q` (removed with the rest of the parameter checks); with two identical points they
return `{0, 0, 0}`, which is the whole plane and will answer every later predicate from nonsense.

### Example: ABC467 D (`example_geo.cpp`)

Two circles with a common centre through `P,Q` and `R,S` exist iff the perpendicular bisectors of `PQ`
and `RS` meet. That is four lines of code:

```cpp
line l1 = perp_bisector(p, q), l2 = perp_bisector(r, s);
qpt o;
bool ok = line_inter(l1, l2, o) || same_line(l1, l2);
```

Without the header the same problem is usually written as `dot(a,b)² == len(a)·len(b)`; that form is
degree 4, wraps at `ll`, and reports a *phantom* "parallel" whenever the true cross is ≡ 0 mod 2³²
(measured: 2 hand-built cases inside the stated coordinate bounds printed the wrong answer while 8 000
random full-range cases agreed with the truth).

### Speed and length (measured, `tests/bench_geo.cpp`)

Same input, same process, best of 5, M5. The references are the real KACTL/Boboge sources, pasted in and
compiled side by side (macros expanded, nothing else changed).

| workload | `geo.hpp` | reference | note |
|---|---|---|---|
| `seg_int`, 2·10⁶ pairs | **5.4 ns** | Boboge `checkcapSegSeg` 6.3 ns · KACTL `segInter` 11.5 ns | mine returns 0/1/2; Boboge returns the same; KACTL builds a `vector`/`set` of points |
| `in_poly`, 16-gon, 2·10⁶ queries | **16.7 ns** | KACTL 15.7 ns · Boboge 40.1 ns | exact integer, no eps |
| `convex_hull`, 10⁵ points | **4.96 ms** | KACTL `convexHull` 4.66 ms | same hull (29 vertices); mine also dedupes and handles collinear input |
| `area2`, 10⁶ vertices | **0.3 ns** | KACTL `polygonArea2` 0.2 ns | KACTL accumulates in `ll` and wraps on a long polygon; this one is `__int128` |
| `polar_sort`, 10⁵ points | **5.6 ms** | `atan2` comparator 21.0 ms | 3.8× faster and exact (no `atan2`, no eps) |
| `line_inter`, 2·10⁶ pairs | **478 ns** | `long double` Cramer 1.2 ns | the exact rational result + `gcd` reduction is what it costs; `lx()`/`ly()` are 2 divisions |

Per-routine code size (lines, comments excluded): `seg_int` 7, `in_poly` 10, `line_inter` 9, `area2` 5,
`convex_hull` 19, `polar_sort` 10, `on_seg` 3, `orient` 1, `norm_line` 6 — 179 lines for the whole header
against 39 (KACTL `Point.h`) + 40 (`SegmentIntersection.h`) + 33 (`InsidePolygon.h`) + 43 (`ConvexHull.h`)
for the same coverage, and the KACTL versions are templated on `Point<T>` and carry no normalised lines.

Three shapes were taken from the templates because they are both shorter and faster: the two-pass hull
buffer (`s = --t` shares one array between the passes, which also removes the `pop_back` bookkeeping), the
hoisted-last-term shoelace (no `%` per edge), and computing each edge's cross once in `in_poly` and
reusing it for both the boundary test and the side test. Two hot spots were fixed with measurements, not
guesses: `norm_line`'s gcd moved from `__int128` to `int64` (160 → 55 ns per `line_of`) and `igcd` became
a binary gcd because 128-bit `%` is a libcall (`line_inter` 745 → 478 ns; the residues mod `det` before
the gcd are worth another 20%).

What is deliberately NOT optimized: `line_inter` keeps its exact reduced result instead of a 1.2 ns
`long double` one. That ratio is the price of exactness, and it buys "two intersections that should be
equal compare equal" — the property that makes this header usable for decisions rather than for printing.

### What is deliberately not here

Integer-only. Anything that constructs a non-lattice point (circle–line, circle–circle, circumcentre of
real coordinates), anything that needs a distance comparison in floating point, and the heavy polygon
machinery (half-plane intersection, polygon clipping, area of a union, minimum enclosing circle) does
not belong in a header that promises exactness — it belongs in a second file with `long double` and a
documented epsilon policy.

### Tests

- `python3 tests/stress_geo.py <binary> [scale]` — differential fuzz against exactly computed
  references that use a **different method per predicate**: parametric `Fraction` solve vs `orient()`
  side tests for `seg_int`; an explicit rational x-intersection ray cast with a `[y1,y2)` convention vs
  the cross-sign test with a `(a.y>p.y) != (b.y>p.y)` convention for `in_poly`; an angular-gap
  extreme-point test plus `Fraction` ordering vs monotone chain for both `convex_hull` modes; 2×2 Cramer
  with `Fraction` vs normalised triples for the lines; pairwise exact cross monotonicity for
  `polar_sort`. Coordinate regimes: |c| ≤ 3, |c| ≤ 8, a small grid, ±10⁹ with 2³⁰-scale values, and
  full-range random, plus a block of deliberately all-collinear and duplicate-heavy hull inputs.
  Measured: 64 835 cases, 0 mismatches at `-O2`; 6 515 cases, 0 mismatches and no ASan/UBSan diagnostic.
  Mutation check: deleting the all-collinear guard from a copy of the header turns this run red
  (114 mismatches at scale 60) — the test actually holds that line.
- `example_geo.cpp` also cross-checks 9 000 random cases plus two overflow-adversarial cases against a
  `Fraction` reference (0 mismatches).
- Independent second opinion (different author, own oracle: gift wrapping for the hull, winding number
  for `in_poly`, the trapezoid formula for the area, `Fraction` everywhere): 294 040 cases across four
  seeds, 0 mismatches; ASan+UBSan clean. That pass is what found the `keep_collinear` duplicate-vertex
  bug on all-collinear input and the missing `-DNDEBUG` gates, both fixed here.
- `tests/bench_geo.cpp` — the table in "Speed and length" above, with a checksum so nothing is optimized
  away, and an answer-by-answer comparison against each reference (2 000 000/2 000 000 segments, 2 000 000
  point-in-polygon answers, identical hull sizes, identical areas).
- What comes next, in plain words, is `geometry-roadmap.md`: one entry per missing primitive (what the
  object is, the problem shape, the idea, the size, the trap, an AOJ problem to practice on), so each one
  can be added after it has been studied rather than blind-copied.
- Judge proof: 13 AOJ CGL problems (`CGL_1_A/1_B/1_C/2_A/2_B/2_C/3_A/3_B/3_C/4_A/4_B/4_C/5_A`), 21
  official samples, all passing on this header — including `CGL_4_A` (`keep_collinear = true`), `CGL_4_B`
  (calipers on `dist2`) and `CGL_5_A` (closest pair with exact integer distances).

## Disjoint set union (dsu.hpp)

```cpp
dsu d(n);          // n singletons
d.find(v);         // representative of v (path compression)
d.merge(a, b);     // union by size; a no-op if they are already together
```

20 lines, the standard two-optimisation version: `alpha(n)` amortised. Members are `p` (parent) and `s`
(component size).

Verified by `tests/stress_dsu.cpp` (**1 012 863 checks**): merge/find sequences against a brute-force
component table, a 20 000-long path, self-merges and the same pair merged three times, and `n = 1`.

## Ternary search (tern.hpp)

```cpp
ll x = tern(l, r, f);   // an argmin of f over the integers [l, r]
```

`f` must be convex (its differences non-decreasing) — a flat step before the drop is not allowed, and the
3-ary rule is wrong there; `-f` turns it into a maximum. Returns an index attaining the minimum, so the
minimum itself is `f(x)`. O(log(r - l)) evaluations of `f`: 104 measured on `[0, 1e9]`, 2 per ternary step
plus at most 3 in the final scan.

Verified by `tests/stress_tern.cpp` (**161 427 checks** at scale 20): random convex sequences with huge
values and negative coordinates against a brute-force scan, single point / constant / plateau minima /
monotone / symbolically-checked `1e12`-wide ranges, and an evaluation-count guard.

## Sparse table and LCA (spar.hpp, lca.hpp)

```cpp
spar<int> st(a);          // build O(n log n)
int mn = st.prod(l, r);   // min over [l, r), O(1), l < r
lca L(g);                 // tree g; root 0 (lca L(g, r) for another root)
int w = L.get(a, b);      // O(1)
```

`spar<T>` is min only (all three sparse tables in the solved CSES set are min). `lca` is KACTL's
Euler-tour time-min trick on top of `spar<int>`, built iteratively — the n = 200 000 path builds in
2.9 ms, and the recursive KACTL/benq shape is not used. At n = q = 2·10⁵, Euler+`spar` took
6.4–6.7 ms build and 1.6–1.9 ms for 200 000 queries; binary lifting 5.4–5.8 ms and 28.5–29 ms.
`spar` build 1.6–2.4 ms, 200 000 queries 0.43–0.57 ms (KACTL RMQ in the same run 1.7–2.0 ms /
0.44–0.55 ms).

Verified by `tests/stress_spar.cpp` (**3 629 680 checks** at scale 20): random int/long long arrays,
duplicates, extremes and n = 1 against brute force. `tests/stress_lca.cpp` (**5 967 134 checks** at
scale 20): random relabeled trees and random roots, all pairs for n ≤ 12, 1-indexed graphs (vertex 0
unused), n = 1, star, path 200 000; both clean under ASan+UBSan.

## Max flow (flow.hpp)

`dinic` — one flat edge array of `{to, residual, original}`, recursive blocking-flow dfs, `long long`
capacities, 46 code lines (72 lines including the 19-line comment header and the 5 includes; benq's
dinic is 49 lines with no min cut, no per-edge flow, no limit and no scaling). One file: the fastest version is also the shortest, so there
is no `_fast` twin.

| call | meaning |
|---|---|
| `dinic(n)` | `n` vertices, 0-based |
| `int addEdge(u, v, cap, rc = 0)` | add `u->v` with `cap`; `rc > 0` also gives the reverse arc that capacity (an undirected edge, or a Gomory–Hu edge). Returns the edge id |
| `F calc(s, t, lim = ∞, scale = false)` | the max flow, or `min(maxflow, lim)`; `scale` turns capacity scaling on |
| `F flow(id)` | net flow through that edge (`original - residual`): `[0, cap]` for a directed edge, `[-rc, cap]` for an undirected one |
| `bool inCut(v)` | `v` on the source side of the minimum cut — **only after an unlimited `calc`** |
| `void reset()` | zero every flow, keep the graph (Gomory–Hu runs V−1 flows on one object) |

### The four extras, and the one trap

- **Minimum cut** — `calc` ends on a *failed* bfs, so the level array it leaves **is** the source side:
  cut edges are `inCut(u) && !inCut(v)`. That is CSES 1695 ("Police Chase") and max-weight closure
  (CF 1082G) for zero extra work. The trap: after `calc(s, t, lim)` that stopped **because the limit was
  reached**, the bfs *succeeded*, so the array is an arbitrary reachability layer, not a cut. The header
  says so; nothing else protects you.
- **Per-edge flow** — `flow(id)` reconstructs the answer itself: matched pairs (CSES 1696), the k
  edge-disjoint paths (CSES 1711), the tiling (ACL practice2 D). Costs 8 B/edge for the original capacity.
- **Early stop** — `calc(s, t, lim)` returns `min(maxflow, lim)`; needed for "find k paths and stop",
  binary search on a flow value, and the lower-bound feasibility check.
- **Reuse** — `reset()` restores every residual from the original, so V−1 flows share one object.

### Contract edges (each one is a line of code, all regression-tested)
- `calc(s, t)` with `s == t` returns **0**, not the limit: `dfs` would otherwise answer `f` immediately.
- `inCut(v)` before any `calc` is **false for every v** — the level array is initialised in the
  constructor, so reading it without a run cannot segfault (it did, and that is why the line exists).
  `reset()` clears it too, so a cut is never "remembered" across runs.
- Caller bugs assert instead of corrupting silently: negative capacity or `rc`, `c + rc > LLONG_MAX`
  (the reverse residual's `c += d` would wrap), and `s`/`t` outside `[0, n)` (a heap write, not a wrong
  answer — that one is the most dangerous of the lot).
- A maxflow above `LLONG_MAX` **saturates** at `LLONG_MAX` rather than wrapping, and `calc` **consumes**
  the graph: on a solved object a second `calc` returns the *extra* flow, `0` for the same pair. Two
  lines of comment because a wrong second call looks exactly like a wrong algorithm.
- Recursion depth: 104 553 frames on an 8 MB stack at `-O2` (87 128 at `-O1`, 74 679 at `-O0`), so the
  "V ≤ 1e5 locally" claim is an `-O2` claim. 256 MB gives ~3.3M frames, 1 GB ~13M.

### What it deliberately does not have
Hopcroft–Karp (dinic is already O(E√V) on unit networks — 1e5+1e5 vertices with 2e5 edges, 150 ms),
a second engine (KACTL ships push-relabel; benq instead keeps `HLPP.h` in the same notebook — that is
the right later addition, not this file), `change_edge`, scalable-by-default, and lower-bound
circulation (a separate ~30-line wrapper over this one).

### Speed
`tests/bench_flow.cpp`, this Mac, clang -O2, min of 3-5 interleaved runs, **the same graph object for
both columns** and the two flows compared (so a column cannot win by solving an easier instance):

| family | plain | scaled |
|---|---|---|
| random sparse V=1e5, E=1e6, caps 1e9 | 153 ms | 315 ms |
| unit bipartite 1e5+1e5, E=2e5 | 279 ms | 292 ms |
| dense V=1500 (≈2.2e6 edges) | 45 ms | 334 ms |
| layered 10×2e4, caps 1e9 | 1012 ms | 7608 ms |
| **chain + cheap shortcuts n=1e4** (adversarial) | **4094 ms** | **0.7 ms** |
| chain + cheap shortcuts n=1e5 | (does not finish) | 8.8 ms |

Scaling is a deliberate gamble, so it is off by default: it turns a minutes-long worst case into
milliseconds and costs 1.05–7.5× on everything else. Call it when the graph is a wide chain with many
small shortcuts, or when a plain run has already blown the time limit.

### Verification
- `tests/stress_flow.cpp` — two independent oracles: **brute-force min-cut enumeration** over every
  subset on tiny graphs (≤7 vertices, caps ≤4, including self-loops, parallel edges, `rc > 0`), and
  **Edmonds–Karp** on medium ones (≤60 vertices, 4 shapes), which is a different algorithm. It also
  checks conservation and `0 ≤ flow(id) ≤ cap` per edge, that the reported cut is worth exactly the flow,
  `calc(s, t, lim) == min(lim, flow)` for every `lim`, that `reset()` reproduces the run, and that
  `scale = true` agrees with `scale = false`. Measured: **301 500 graphs / 5 057 440 checks, 0 failures**
  at `-O2`, and 60 300 graphs / 1 009 495 checks with ASan+UBSan and no diagnostic.
- **A speed guard is part of the suite**, because the worst bug this header had was invisible to every
  value check: `calc` calling `dfs` once per BFS instead of looping the blocking flow — all answers
  correct, every phase pushing one path — 12 000 phases for 12 000 units, and 0.25 s of matching at
  1e5+1e5 became minutes. The guard runs a 2e4+2e4/4e4 bipartite matching with a 500 ms budget (real cost 17 ms).
- Mutation check: 7 mutants, **6 caught** — `flow(id)` returning the residual, `inCut` flipped, `reset` a
  no-op, `lim` ignored, one-path-per-phase and no-current-arc (the last two by the speed guard), each
  turning the suite red (135 181 / 38 695 / 83 640 / 78 036 / 1 / 1 failures). The one survivor,
  `scale_ignored`, is expected: ignoring the `scale` flag changes neither answers nor any budget.
- Independent review and fuzz by two other agents (own oracles: subset min-cut enumeration over all
  2^n subsets, Edmonds–Karp, a hand-written push-relabel): 200 000 tiny + 2 000 medium graphs, zero wrong
  answers, sanitizer-clean apart from the defects they reported. What they found were **not** wrong
  answers but contract edges: `s == t` answering `LLONG_MAX`, a `SEGV` from `inCut()` before any `calc`,
  negative capacities accepted silently, `c + rc` overflowing the reverse residual, and an out-of-range
  `s`/`t` writing past the level array. All five are fixed and covered.
- Head-to-head against benq's `dinic.h` pasted verbatim (same graphs, same answers, min of 3):
  V=1e5/E=1e6 184–206 ms vs 185; unit bipartite 2e5/4e5 285–288 vs 257; dense 1500 20.5 vs 23.3;
  2e5 vertices/4e5 edges 670 vs 685; adversarial chain n=2e4 18.5 s vs 17.2 (both hopeless — 1.5 ms scaled).
  So: parity within a few percent to ~12%, one family slower, and the extra features cost nothing.
- Judge proof: **5 problems, 6 official samples, byte-identical** — CSES 1694 (13-line solution),
  CSES 1695 (`inCut`), CSES 1711 (`flow(id)`), ACL practice2 D (grid tiling via `flow(id)`), CF 1082G
  (two samples, 64-bit answer). Re-run against the final header, not the intermediate one.
- `example_flow.cpp` — runnable: max flow + min cut + per-edge flow on one input.

## Eulerian trail (euler.hpp)

`euler` — iterative Hierholzer over edge ids, **677 characters / 39 code lines** (KACTL's `EulerWalk` is
376 characters but makes the caller build the adjacency *and* guess a start; benq's is 514 plus the 12
macros his notebook defines). Uses `macros.hpp` for `vi`/`vpi`/`pb`/`all`/`rep`/`fi`/`se`.

| call | meaning |
|---|---|
| `euler(n, dir = false)` | `dir = false` undirected, `true` directed |
| `int addEdge(u, v)` | returns the edge id. An undirected edge gets the **same** id in both endpoints, so one `used` flag kills the whole edge |
| `vi tour(int s)` | the trail as edge ids in order, `{}` if this start or this graph gives none |
| `void reset()` | clear the used flags — a tour consumes the graph |

**You pick the start**, which is what buys the ~150 characters of `bal`, an auto-start scan and its
fallbacks: an end vertex for an open trail (`out - in = +1`, or odd degree), any vertex with an edge for
a circuit. `example_euler.cpp` does it in four lines. No assertions anywhere — a bad start is caught by
the walk's own validation, not by a debug guard.

### Why edge ids and not vertices
Two parallel edges are the same pair of vertices, and a loop is a vertex repeated next to itself, so a
vertex list cannot express the answer; the ids are also what the checkers verify. Keep your own copy of
`(u, v)` per id — it costs one `vector<pair<int,int>>` and turns ids into a route in `m+1` steps.

### The four rules that make it correct
- **One id per edge, one `used[]` per id.** Push the same id into both endpoints of an undirected edge.
  Per-direction ids use every undirected edge twice (measured `2,2,0,1,1,0` on a triangle, i.e. a
  plausible tour of double length).
- **Collect on pop, reverse once.** The answer is recorded when a vertex is finished, not when an edge
  is taken. Taking ids on the way down, or reading the push stack bottom-up, both give non-walks that
  look fine on easy input.
- **Validate with the `D` balance, not with a degree pre-pass.** `D[s] = 1`, then `D[x]--, D[y]++` per
  consumed arc; any `D[v] < 0` at the end means the walk jumped between trails (bad start, wrong parity,
  or the graph is not Eulerian). Check it **after** the walk, not per step: a loop that returns to the
  same vertex legitimately dips `D` negative mid-walk. Removing this check makes 28 800 of the suite's
  cases return a fake trail instead of `{}`, so it is not a "cannot happen" guard.
- **`|answer| == m` is the connectivity test.** Edges in a second component can't be consumed, so a short
  answer *is* the "no single trail" answer — no DSU needed.

### Speed
`tests/bench_euler.cpp`, KACTL's `EulerWalk` pasted verbatim, same graphs, min of 3:

| graph | `euler.hpp` | KACTL |
|---|---|---|
| union of random cycles, n=1e5, m=1e6 | 51.7 ms | 52.2 ms |
| path, n=1e6 (open trail) | 10.8 ms | 11.1 ms |

Both answer `{}` on a 1000-component graph, as they should.

### What it deliberately does not have
- **Per-component tours.** `tour()` gives the circuit; if a problem wants one per component, feed each
  component in. It only earns its lines for problems that literally ask for it.
- **Auto-start.** Costs ~150 characters in the header, and the statement usually names the start.
- **Lexicographically smallest tour.** Sorting the adjacency gets you most of the way, but you must sort
  **descending** (this loop pops from the back) and edge-label lex-min needs weight order, not
  neighbour order.
- **Minimum trail count / Eulerian path cover**: a DSU plus two counters, kept out.

### Verification
- `tests/stress_euler.cpp` — independent oracle (parity + one edge-component) and every returned tour
  checked to be a legal walk over distinct ids: **657 399 graphs / 309 881 checks, 0 failures** at `-O2`;
  219 178 graphs / 103 431 checks clean under ASan+UBSan. Loops, parallel edges, isolated vertices,
  directed paths, and the explicit-start contract (`tour(mid)` must be `{}`).
- `tests/bench_euler.cpp` — the table above with KACTL's answer compared vertex-count for id-count.
- `example_euler.cpp` — prints the route as vertices and as ids; needs `tour(s)` with a start it computes.
- Judge proof (earlier revision of this header, same algorithm): CSES 1691 legal route validated
  edge-by-edge, CSES 1693 byte-identical, Kattis `eulerianpath` 3/3 byte-identical, USACO `fence`
  byte-identical.

## String hashing (hash.hpp)

`hashes` — double polynomial hash of a string (or an array of non-negative values), **1284 characters /
44 lines**. Substring hash in O(1) after O(n), answers as one comparable value.

| call | meaning |
|---|---|
| `hashes<> h(s)` | build from a `string`, `vector<char>`, `vector<int>` or a literal; the base is drawn once, per process |
| `h.get(l, r)` | hash of `s[l] … s[r-1]` — **half-open**, like `prod(l, r)`; `get(l, l) == 0` and `get(0, n) == h.h[n]` |
| `h.get(a, a+len) == h.get(b, b+len)` | the two substrings are equal (probabilistically — see below) |
| `hashes<998244353, 1000000007>` | other prime moduli, both below 2³¹ |
| `h.h[i]`, `h.pw[i]` | the prefix hashes and the powers, if you need `hash(a)·b^(n-m) + hash(b) == hash(a+b)` |

```cpp
string t; cin >> t;
hashes<> h(t);                          // built once; the literal form hashes h("abc")
if (h.get(l, r) == h.get(l2, r2)) ...   // equal substrings of the same length
```

LCP of two suffixes, the second most common use — 7 lines, no suffix array:

```cpp
auto lcp = [&](int i, int j){
    int lo = 0, hi = int(t.size()) - max(i, j);
    while (lo < hi){
        int m = (lo + hi + 1) / 2;
        if (h.get(i, i + m) == h.get(j, j + m)) lo = m; else hi = m - 1;
    }
    return lo;
};
```

### Why the base is random and drawn per run

A fixed base is the whole vulnerability: with `b` and the modulus known, an adversary builds two
different strings with the same polynomial value (Thue–Morse beats mod 2⁶⁴ outright; KACTL ships a
separate `Hashing-codeforces.h` with a base taken from `gettimeofday` for exactly this). Two prime
moduli with random bases turn that into a ~2⁻⁹⁰ search. The cost of the randomness: **values are only
comparable within one run** — never hardcode a hash, never compare a hash with one printed earlier.
`h.b` is exposed if you want to print it while debugging.

### Rules and limits

- **Half-open `get(l, r)`**, length `r - l`. Indices are not checked: `l > r` reads out of bounds and
  `r > n` past the end — a wrong index is the caller's bug, same rule as the segment tree point ops.
- **Elements must be non-negative and below both moduli.** A `vector<int>` value ≥ 1e9+7 is reduced, so
  it silently aliases with `value - modulus`; the intended inputs are characters and small integers.
- **Length is not mixed into the value**: `""` and `"\0"` both hash to 0. Only matters if you compare
  substrings of *different* lengths, which is never the intended use.
- **Two moduli, not two bases**: `hpair` carries `mint<P>` and `mint<Q>`, and `==`/`!=` compare both.
- `q = (mint<7>(1) / 3)` style plain-`int` division traps from `mint.hpp` apply here too (see that section).

### Measured

`tests/stress_hash.cpp`, one fixed instance, `n = 10⁶`, 10⁶ random queries:
build **7.4 ms**, queries **5.2 ns each** (5.6 ns under ASan) on the M5. The double modulus costs the
two `%` divisions per element in the build; the query is `mulmod`, add and subtract, which the compiler
fuses with the two loads.

### What it deliberately does not have

- **A single-modulus 2⁶¹−1 variant.** It was written, verified (0 mismatches over 679 536 oracle values)
  and deleted: same API, 300 fewer characters, 2× faster build — but the double prime field needs no
  `__int128` and no "elements below 2⁶¹" caveat, and Lollo picked the one that reuses `mint.hpp`.
- **Appending.** Build once from the whole string; a growing string needs a rebuild (O(n)) or separate
  hashes joined with the combine law.
- **Suffix array / LCP array, Z, KMP, Manacher.** Hashing answers the queries those structures answer,
  in O(log n) instead of O(1); a suffix array is a separate, much longer header.

### Verification

- `tests/stress_hash.cpp` — every query on every range of 4 000 random strings (alphabet 2–4, n ≤ 12)
  checked against an **independent `__int128` reference** that never calls `mint`, plus the substring
  property *hash equal ⇔ substring equal* over every pair of ranges: **9 202 005 checks** at scale 1,
  **180 084 051** at scale 20, 0 failures; clean under ASan+UBSan.
- `scripts/hash_oracle.py` (this project's tooling) re-reads the dump written by
  `./stress_hash 1 dump.txt` and recomputes every value in Python big integers: **308 358 values, 0 wrong**.
- Boundary set inside the suite: all 256 single bytes (the `char`→code cast must not sign-extend), empty
  string, `get(i,i)`, `get(0,n)`, the combine law, `vector<int>` elements up to 1e9, `hpair` reduction of
  values ≥ 2⁶³, a non-default modulus pair, the base range `[2, P-2]`, and a fixed-instance speed guard
  that fails if the power table stops being built.
- Two independent verifiers during development: 1 833 912 oracle values across four modulus
  configurations, 43 boundary checks, 3/3 planted mutants caught.
