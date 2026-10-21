#!/bin/bash
# Wave 2: bigger campaigns + extra build configurations.
set -u
cd "$(dirname "$0")"
INC=/Users/lollo/Desktop/Programmi/C++/libraries
CXX=/usr/bin/clang++
BASE="-std=c++17 -g -Wall -Wextra -I $INC"
SAN="-fsanitize=address,undefined -fno-sanitize-recover=all"
HARD="-D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_EXTENSIVE"

echo "== hardening flag sanity check (deliberate vector OOB must abort) =="
printf '#include <vector>\n#include <cstdio>\nint main(){ std::vector<int> v(3,7); std::printf("%%d\\n", v[5]); return 0; }\n' > logs/oob_probe.cpp
$CXX -std=c++17 -O1 $HARD logs/oob_probe.cpp -o bin/oob_probe 2>&1 | head -5
./bin/oob_probe; echo "oob_probe rc=$? (non-zero => hardening engaged)"

echo "== wave-2 builds =="
$CXX $BASE -O0 $SAN fuzz_seg.cpp  -o bin/fuzz_seg_O0_san  2> logs/build_w2_seg_O0.log;   echo "seg O0+san rc=$?"
$CXX $BASE -O0 $SAN fuzz_lazy.cpp -o bin/fuzz_lazy_O0_san 2> logs/build_w2_lazy_O0.log;  echo "lazy O0+san rc=$?"
$CXX $BASE -O1 $SAN $HARD fuzz_seg.cpp  -o bin/fuzz_seg_hard  2> logs/build_w2_seg_hard.log;  echo "seg hard rc=$?"
$CXX $BASE -O1 $SAN $HARD fuzz_lazy.cpp -o bin/fuzz_lazy_hard 2> logs/build_w2_lazy_hard.log; echo "lazy hard rc=$?"
for f in logs/build_w2_*.log; do printf '%s: %s bytes\n' "$f" "$(wc -c < "$f")"; done

export ASAN_OPTIONS=abort_on_error=1:detect_leaks=0
export UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1

echo "== 2000-seed campaign (O1+san) =="
./bin/fuzz_seg_O1_san 2000 > logs/w2_seg_2000.log 2>&1;  echo "seg 2000 rc=$?"
./bin/fuzz_lazy_O1_san 2000 > logs/w2_lazy_2000.log 2>&1; echo "lazy 2000 rc=$?"

echo "== hardening build, 400 seeds =="
./bin/fuzz_seg_hard 400 > logs/w2_seg_hard.log 2>&1;   echo "seg hard rc=$?"
./bin/fuzz_lazy_hard 400 > logs/w2_lazy_hard.log 2>&1; echo "lazy hard rc=$?"

echo "== -O0 sanitizer build, 400 seeds =="
./bin/fuzz_seg_O0_san 400 > logs/w2_seg_O0.log 2>&1;   echo "seg O0 rc=$?"
./bin/fuzz_lazy_O0_san 400 > logs/w2_lazy_O0.log 2>&1; echo "lazy O0 rc=$?"

echo "== huge-n mode (n up to 100000) =="
./bin/fuzz_seg_O1_san huge  > logs/w2_seg_huge.log 2>&1;  echo "seg huge rc=$?"
./bin/fuzz_lazy_O1_san huge > logs/w2_lazy_huge.log 2>&1; echo "lazy huge rc=$?"
./bin/fuzz_seg_hard huge  > logs/w2_seg_huge_hard.log 2>&1;  echo "seg huge hard rc=$?"
./bin/fuzz_lazy_hard huge > logs/w2_lazy_huge_hard.log 2>&1; echo "lazy huge hard rc=$?"

echo "== wave-2 summary =="
for f in logs/w2_seg_2000.log logs/w2_lazy_2000.log logs/w2_seg_hard.log logs/w2_lazy_hard.log logs/w2_seg_O0.log logs/w2_lazy_O0.log logs/w2_seg_huge.log logs/w2_lazy_huge.log logs/w2_seg_huge_hard.log logs/w2_lazy_huge_hard.log; do
  printf '%s : %s PASS lines, last: ' "$f" "$(grep -c '^PASS' "$f" 2>/dev/null | tr -d '\n')"; tail -n 1 "$f" | tr -d '\n'; printf '\n'
done
