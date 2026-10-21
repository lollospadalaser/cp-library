#!/bin/bash
# Compile and run the adversarial differential fuzzers + contract probes.
# Never touches the two headers; all work happens in this directory.
set -u
cd "$(dirname "$0")"
INC=/Users/lollo/Desktop/Programmi/C++/libraries
CXX=/usr/bin/clang++
BASE="-std=c++17 -g -Wall -Wextra -I $INC"
SAN="-fsanitize=address,undefined -fno-sanitize-recover=all"
mkdir -p bin logs

echo "== builds =="
$CXX $BASE -O1 $SAN fuzz_seg.cpp  -o bin/fuzz_seg_O1_san  2> logs/build_seg_O1san.log
echo "fuzz_seg O1+san build rc=$?"
$CXX $BASE -O2 $SAN fuzz_seg.cpp  -o bin/fuzz_seg_O2_san  2> logs/build_seg_O2san.log
echo "fuzz_seg O2+san build rc=$?"
$CXX $BASE -O2      fuzz_seg.cpp  -o bin/fuzz_seg_O2      2> logs/build_seg_O2.log
echo "fuzz_seg O2 build rc=$?"
$CXX $BASE -O1 $SAN fuzz_lazy.cpp -o bin/fuzz_lazy_O1_san 2> logs/build_lazy_O1san.log
echo "fuzz_lazy O1+san build rc=$?"
$CXX $BASE -O2 $SAN fuzz_lazy.cpp -o bin/fuzz_lazy_O2_san 2> logs/build_lazy_O2san.log
echo "fuzz_lazy O2+san build rc=$?"
$CXX $BASE -O2      fuzz_lazy.cpp -o bin/fuzz_lazy_O2     2> logs/build_lazy_O2.log
echo "fuzz_lazy O2 build rc=$?"
$CXX $BASE -O1 $SAN asserts_contract.cpp -o bin/asserts_O1_san 2> logs/build_asserts.log
echo "asserts O1+san build rc=$?"
$CXX $BASE -O2 asserts_contract.cpp -o bin/asserts_O2 2>> logs/build_asserts.log
echo "asserts O2 build rc=$?"

echo "== build warnings (should be none) =="
for f in logs/build_*.log; do printf '%s: %s bytes\n' "$f" "$(wc -c < "$f")"; done

export ASAN_OPTIONS=abort_on_error=1:detect_leaks=0
export UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1

echo "== fuzz_seg: default 150 seeds (O1+san / O2+san / O2) =="
./bin/fuzz_seg_O1_san 150 > logs/run_seg_O1san.log   2>&1; echo "rc=$?"
./bin/fuzz_seg_O2_san 150 > logs/run_seg_O2san.log   2>&1; echo "rc=$?"
./bin/fuzz_seg_O2     150 > logs/run_seg_O2.log      2>&1; echo "rc=$?"
echo "== fuzz_seg: edge + big =="
./bin/fuzz_seg_O1_san edge > logs/run_seg_edge.log   2>&1; echo "rc=$?"
./bin/fuzz_seg_O1_san big  > logs/run_seg_big.log    2>&1; echo "rc=$?"
./bin/fuzz_seg_O2     edge > logs/run_seg_edge_O2.log 2>&1; echo "rc=$?"

echo "== fuzz_lazy: default 150 seeds (O1+san / O2+san / O2) =="
./bin/fuzz_lazy_O1_san 150 > logs/run_lazy_O1san.log 2>&1; echo "rc=$?"
./bin/fuzz_lazy_O2_san 150 > logs/run_lazy_O2san.log 2>&1; echo "rc=$?"
./bin/fuzz_lazy_O2     150 > logs/run_lazy_O2.log    2>&1; echo "rc=$?"
echo "== fuzz_lazy: edge + big =="
./bin/fuzz_lazy_O1_san edge > logs/run_lazy_edge.log 2>&1; echo "rc=$?"
./bin/fuzz_lazy_O1_san big  > logs/run_lazy_big.log  2>&1; echo "rc=$?"
./bin/fuzz_lazy_O2     edge > logs/run_lazy_edge_O2.log 2>&1; echo "rc=$?"

echo "== assert-contract probes =="
./bin/asserts_O1_san > logs/run_asserts_O1san.log 2>&1; echo "rc=$?"
./bin/asserts_O2     > logs/run_asserts_O2.log    2>&1; echo "rc=$?"

echo "== cross-build log identity (md5) =="
md5 -q logs/run_seg_O1san.log logs/run_seg_O2.log logs/run_seg_edge.log logs/run_seg_edge_O2.log
md5 -q logs/run_lazy_O1san.log logs/run_lazy_O2.log logs/run_lazy_edge.log logs/run_lazy_edge_O2.log

echo "== tails =="
for f in logs/run_seg_O1san.log logs/run_lazy_O1san.log logs/run_seg_edge.log logs/run_lazy_edge.log logs/run_seg_big.log logs/run_lazy_big.log; do
  printf '%s : ' "$f"; grep -c '^PASS' "$f" 2>/dev/null | tr -d '\n'; printf ' PASS lines, last: '; tail -n 1 "$f" 2>/dev/null | tr -d '\n'; printf '\n'
done
printf 'asserts: '; tail -n 1 logs/run_asserts_O1san.log
printf 'asserts O2: '; tail -n 1 logs/run_asserts_O2.log
