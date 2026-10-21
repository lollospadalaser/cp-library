#!/bin/bash
# run_all.sh — rebuild and run the complete verification battery, logging
# every raw output. Header originals are never modified.
set -u
B=/Users/lollo/.hermes/cache/scratch/verify_segtree/B
LIB=/Users/lollo/Desktop/Programmi/C++/libraries
LOG=$B/run_all_log.txt
: > "$LOG"
say() { echo "$@" | tee -a "$LOG"; }

say "===== $(date) ====="
say "--- header hashes (must match after run) ---"
sha256sum "$LIB/seg.hpp" "$LIB/lazy_seg.hpp" | tee -a "$LOG"

say ""
say "--- build all (clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra) ---"
set -e
clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -I "$LIB" "$B/exhaustive_seg.cpp" -o "$B/exhaustive_seg"
clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -I "$LIB" "$B/exhaustive_lazy.cpp" -o "$B/exhaustive_lazy"
clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -I "$LIB" "$B/assert_probe.cpp" -o "$B/assert_probe"
clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -I "$LIB" "$B/large_n_probe.cpp" -o "$B/large_n_probe"
set +e
say "build OK"

say ""
say "--- exhaustive_seg (n=1..16 all (l,r)/(l,X) grids, 4 Info families; large-n search grid) ---"
"$B/exhaustive_seg" | tee -a "$LOG"

say ""
say "--- exhaustive_lazy (per-op full element verification, 4 algebras + bursts + systematic grids) ---"
"$B/exhaustive_lazy" | tee -a "$LOG"

say ""
say "--- assert probes: each case must abort (exit 134) with the documented assert ---"
for w in $(seq 0 22); do
  out=$("$B/assert_probe" $w 2>&1); rc=$?
  echo "case=$w exit=$rc :: $(echo "$out" | head -1)" >> "$LOG"
done
say "assert probes done (23 cases, see lines above)"

say ""
say "--- large_n_probe (n=100000) ---"
"$B/large_n_probe" | tee -a "$LOG"

say ""
say "--- instrumented index-bound check (copies of headers, max node index vs 4n+5) ---"
cd "$B" && python3 gen_instrumented.py >> "$LOG" 2>&1
cd "$B/inst" && clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra inst_seg.cpp -o inst_seg && \
  clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra inst_lazy.cpp -o inst_lazy
"$B/inst/inst_seg" | tee -a "$LOG"
"$B/inst/inst_lazy" | tee -a "$LOG"

say ""
say "--- reference stress tests (from libraries/tests, -O2, as cross-check) ---"
"$B/ref_stress_seg" | tee -a "$LOG"
"$B/ref_stress_lazy" | tee -a "$LOG"

say ""
say "--- mutation battery (copies only; every mutation must be CAUGHT) ---"
"$B/mutation_test.sh" >> "$LOG" 2>&1
grep -E 'CAUGHT|MISSED|META' "$LOG" | tail -12 | tee -a "$LOG" >/dev/null
grep -c 'CAUGHT' "$LOG" | xargs -I{} echo "mutations CAUGHT: {}" | tee -a "$LOG"
grep -c 'MISSED' "$LOG" | xargs -I{} echo "mutations MISSED: {}" | tee -a "$LOG"

say ""
say "--- final header hashes (must be unchanged) ---"
sha256sum -c "$B/orig_hashes.txt" | tee -a "$LOG"
say "===== done ====="
