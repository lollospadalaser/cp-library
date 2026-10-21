# Independent verification of seg.hpp / lazy_seg.hpp (2026-10-02)

Two adversarial verifier agents tested the library headers against brute force.
**Both found ZERO bugs.** Header sha256 at verification time:

> **Update (same day, later):** the headers were then replaced by the compact
> contest edition and `map()` switched to half-open ranges. The stress suite in
> `tests/` was re-run against the new files — all green. The hashes below refer to
> the earlier full versions; treat this folder as historical evidence.

- `seg.hpp`       063a4a227682a6e2207728d439a3ad3f723cf281a5be1060a2684e4b93f4c1bc
- `lazy_seg.hpp`  97d6d7c6250a02cf8142ddb75a7e3ce43a65958efb6927f82d7f4c4b5e18e538

If either header's hash has changed, this verification is stale — re-run
`../stress_seg.cpp` / `../stress_lazy.cpp` and consider a fresh adversarial pass
(see the `cp-segtree-library` skill for the verification loop).

- `A/` — differential fuzzing campaign: 58,429 seed-runs, 77.5M ops, 5 build
  configs (-O0..-O2 +/- ASan/UBSan + libc++ hardening), non-commutative monoids,
  matrix-conjugation lazy tags, negative values with valid monotone predicates,
  contract re-check at every search call, out-of-range assert probes.
  Sources + logs included (`A/EVIDENCE.md`); scripts may reference their original
  scratch paths.
- `B/` — exhaustive n=1..16 parameter grids (all l/r and l/X combos), per-op full
  sweeps, mutation battery (11/11 planted bugs caught), node-index instrumentation
  (max index never reaches 4n+5), line-by-line review. Sources + logs included
  (`B/FINAL_SUMMARY.txt`).

The two headers were never modified by either verifier (hashes identical
before/after). Both were produced on this machine (M5).
