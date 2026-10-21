# Evidence log — adversarial testing of seg.hpp / lazy_seg.hpp

Workspace: /Users/lollo/.hermes/cache/scratch/verify_segtree/A
Headers under test (NEVER modified):
- /Users/lollo/Desktop/Programmi/C++/libraries/seg.hpp        sha256 063a4a227682a6e2207728d439a3ad3f723cf281a5be1060a2684e4b93f4c1bc
- /Users/lollo/Desktop/Programmi/C++/libraries/lazy_seg.hpp   sha256 97d6d7c6250a02cf8142ddb75a7e3ce43a65958efb6927f82d7f4c4b5e18e538

## What was built (all new; reference tests were only read for the interface, never rerun)
- fuzz_seg.cpp      — differential fuzzer for SegTree, 3 Info types:
    TXOR    xor-sum + "bad" flag; predicate bad==0
    TMAXMIN max/min over signed values; max_right mx<C, min_left mn>C
    TTRI    NON-COMMUTATIVE saturating upper-triangular matrices [[a,b],[0,1]];
            predicate (0,1)-entry b<K, provably monotone both directions
- fuzz_lazy.cpp     — differential fuzzer for LazySegTree, 4 (Info,Tag) pairs:
    LSUMADD    range add + (sum,mn,mx) with NEGATIVE values; preds mx<C / mn>C
    LSUMASSIGN range assign + (sum,mn,mx) with negatives; preds mx<C / mn>C
    LSUMNN     range add, NONNEGATIVE values; pred sum<C (both directions)
    LMATCONJ   2x2 matrices mod 998244353 under matrix MULTIPLICATION
               (non-commutative); tag = conjugation X -> P X P^-1, P=[[a,b],[0,1]], a!=0;
               search pred cnt<K; full-state cross-checks after every search
- known_answers.cpp — 28 hand-computed checks (validates oracle semantics)
- asserts_contract.cpp — 18 forked probes that bad bounds / n=0 / f(e())==false abort (SIGABRT)
- run_all.sh / run_wave2.sh — build & run matrix

## Build configurations (all with -Wall -Wextra, zero warnings; assert() left ENABLED)
clang++ -std=c++17 -g -Wall -Wextra -I <libraries> \
  {-O1|-O2|-O0} -fsanitize=address,undefined -fno-sanitize-recover=all
plus one build with -D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_EXTENSIVE
(hardening verified engaged: deliberate vector OOB probe traps with rc=133)

## Results: NO counterexample found in either header
- 58,429 PASS seed-runs; 77,554,000 operation iterations total
- max_right calls 11,622,067; min_left 11,635,821; prod brute-compares 17,392,455
- lazy: range applies 7,194,647; point applies 4,812,991
- set 14,460,352; get 6,152,180; all_prod checks 4,283,487
- 5000-seed campaigns on -O2+ASan/UBSan: seg 15,000 PASS runs / 22.5M ops, lazy 20,000 PASS runs / 24M ops
- grep '^FAIL' logs/*.log  -> none;  grep 'AddressSanitizer|runtime error|Assertion' -> none
- byte-identical outputs across -O1san/-O2san/-O2/-O0san/hardening builds (md5, wave1 console)

## Wave-2 console (raw)
== builds ==            all rc=0, build logs 0 bytes
== 2000-seed campaign == seg 2000 rc=0 (6000 PASS), lazy 2000 rc=0 (8000 PASS)
== hardening 400 seeds == seg rc=0 (1200 PASS), lazy rc=0 (1600 PASS)
== -O0+san 400 seeds == seg rc=0 (1200 PASS), lazy rc=0 (1600 PASS)
== huge-n (n up to 100000) == seg/lazy rc=0 on O1san, hardening, O0
== md5 cross-build identity (wave 1) ==
  0feab15d424d2e597991bf0a81e2a2ec  run_seg_O1san.log
  0feab15d424d2e597991bf0a81e2a2ec  run_seg_O2.log
  729deaa1ce86ac23edf6190378c6dbe8  run_seg_edge.log
  729deaa1ce86ac23edf6190378c6dbe8  run_seg_edge_O2.log
  4327c13a064e8839d92c87051061af21  run_lazy_O1san.log
  4327c13a064e8839d92c87051061af21  run_lazy_O2.log
  38dd0299b3039a2714f65e29d057d53a  run_lazy_edge.log
  38dd0299b3039a2714f65e29d057d53a  run_lazy_edge_O2.log

## FALSE POSITIVE found and fixed in MY harness (NOT a library bug)
First smoke run failed on seed 1. Trace (raw):
  TRACE [LSUMADD] seed=1 n=4 iters=1200 id_init=1
  it=0 op=7 applyR l=2 r=3 tag=(add=-3)
  it=1 op=24 applyP p=2 tag=(add=0)
  it=2 op=44 prod l=2 r=3
    tree prod = (sum=-3,mn=4611686018427387901,mx=-4611686018427387907)
    brute prod = (sum=-3,mn=4611686018427387901,mx=-4611686018427387904)
Root cause: my test SumAgg::e() used finite sentinels (mn=1<<62, mx=-(1<<62)); after an
add tag pushed a value below -(1<<62), e()+x != x, i.e. MY Info violated the documented
"e() must be a true neutral" contract. The header's prod(2,3) returned the exact leaf
value (correct under the contract). Fix: cnt-dispatched combine (early return on empty
segment) makes e() an exact neutral; then all 31M ops pass. Lesson: differential oracles
must satisfy the library's own algebraic contracts before they can falsify anything.

## Asserts contract probes (raw excerpt)
OK(abort) : SegTree(n=0) asserts n>=1 | prod(-1,1) | prod(0,n+1) | prod(l>r) | set(n,x) |
            get(-1) | max_right(n+1,f) | max_right(0,f(e)==false) | min_left(-1,f)
OK(abort) : LazySegTree(n=0) | apply(l>r) | apply(r>n) | apply(p==n) | prod(-1,2) |
            set(n,x) | max_right(n+1,f) | min_left(n+1,f) | min_left(0,f(e)==false)
lazy prod(3,3)=e OK (empty range); max_right(4)=4 min_left(0)=0
ALL CONTRACT CHECKS PASS   (both -O1san and -O2 builds)

## Reproduce
cd /Users/lollo/.hermes/cache/scratch/verify_segtree/A
bash run_all.sh     # wave 1
bash run_wave2.sh   # wave 2 (2000 seeds, -O0, hardening, huge-n)
./bin/known_answers ; ./bin/asserts_O1_san
