#!/bin/bash
# mutation_test.sh — prove the test suites have teeth.
# For each deliberate mutation of a COPY of the headers, the corresponding test
# suite MUST fail (exit != 0). Originals are never touched.
set -u
B=/Users/lollo/.hermes/cache/scratch/verify_segtree/B
LIB=/Users/lollo/Desktop/Programmi/C++/libraries
MUT=$B/mut
LOG=$B/mutations_log.txt
mkdir -p "$MUT"
: > "$LOG"

# hash originals before
sha256sum "$LIB/seg.hpp" "$LIB/lazy_seg.hpp" > "$B/orig_hashes.txt"

apply_mut() { # $1=file  $2=old  $3=new
  python3 - "$MUT/$1" "$2" "$3" <<'EOF'
import sys
path, old, new = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(path).read()
n = s.count(old)
if n != 1:
    print(f"PATTERN-COUNT-ERROR {n} for {old!r}", file=sys.stderr); sys.exit(2)
open(path, "w").write(s.replace(old, new))
EOF
}

run_mutation() { # $1=label $2=header $3=test_src $4=old $5=new
  local label="$1" hdr="$2" src="$3" old="$4" new="$5"
  cp "$LIB/seg.hpp" "$LIB/lazy_seg.hpp" "$MUT/"
  if ! apply_mut "$hdr" "$old" "$new" 2>>"$LOG"; then
    echo "META-FAIL $label: mutation pattern not applied" | tee -a "$LOG"; return
  fi
  if ! clang++ -std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra \
        -I "$MUT" -I "$LIB" "$B/$src" -o "$MUT/bin_$label" >>"$LOG" 2>&1; then
    echo "META-FAIL $label: mutated build failed" | tee -a "$LOG"; return
  fi
  out=$("$MUT/bin_$label" 2>&1); rc=$?
  if [ $rc -ne 0 ]; then
    firstline=$(printf '%s\n' "$out" | grep -m1 -E 'FAIL|Assertion|runtime error|AddressSanitizer' | head -c 200)
    echo "CAUGHT   $label (exit=$rc): $firstline" | tee -a "$LOG"
  else
    echo "MISSED!! $label (exit=0) — test suite did NOT catch the mutation" | tee -a "$LOG"
  fi
}

# ---------------- seg.hpp mutations ----------------
run_mutation S1_offbyone_l_mid seg.hpp exhaustive_seg.cpp \
  '// l splits this node
            if (l <= mid)' \
  '// l splits this node
            if (l < mid)'

run_mutation S2_minleft_res seg.hpp exhaustive_seg.cpp \
  'if (nl == nr) { res = nl + 1; found = true; return; }' \
  'if (nl == nr) { res = nl; found = true; return; }'

run_mutation S3_minleft_order seg.hpp exhaustive_seg.cpp \
  '                dfs(dfs, i << 1 | 1, mid + 1, nr);
                if (found) return;
                dfs(dfs, i << 1, nl, mid);
                return;' \
  '                dfs(dfs, i << 1, nl, mid);
                if (found) return;
                dfs(dfs, i << 1 | 1, mid + 1, nr);
                return;'

run_mutation S4_maxright_acc_order seg.hpp exhaustive_seg.cpp \
  'Info cand = acc + t[i];' \
  'Info cand = t[i] + acc;'

run_mutation S5_query_split seg.hpp exhaustive_seg.cpp \
  'if (qr <= mid) return query(i << 1, l, mid, ql, qr);' \
  'if (qr < mid) return query(i << 1, l, mid, ql, qr);'

# ---------------- lazy_seg.hpp mutations ----------------
run_mutation L1_compose_order lazy_seg.hpp exhaustive_lazy.cpp \
  'lz[i] = Tag::compose(f, lz[i]);' \
  'lz[i] = Tag::compose(lz[i], f);'

run_mutation L2_push_no_reset lazy_seg.hpp exhaustive_lazy.cpp \
  '        apply_node(i << 1, l, mid, lz[i]);
        apply_node(i << 1 | 1, mid + 1, r, lz[i]);
        lz[i] = Tag::id();' \
  '        apply_node(i << 1, l, mid, lz[i]);
        apply_node(i << 1 | 1, mid + 1, r, lz[i]);'

run_mutation L3_maxright_missing_push lazy_seg.hpp exhaustive_lazy.cpp \
  '                push(i, nl, nr);
                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1, nl, mid);' \
  '                int mid = (nl + nr) >> 1;
                dfs(dfs, i << 1, nl, mid);'

run_mutation L4_minleft_acc_order lazy_seg.hpp exhaustive_lazy.cpp \
  'Info cand = t[i] + acc;' \
  'Info cand = acc + t[i];'

run_mutation L5_update_bound lazy_seg.hpp exhaustive_lazy.cpp \
  'if (qr > mid) update(i << 1 | 1, mid + 1, r, ql, qr, f);' \
  'if (qr >= mid) update(i << 1 | 1, mid + 1, r, ql, qr, f);'

# hash originals after
sha256sum -c "$B/orig_hashes.txt" | tee -a "$LOG"
echo "--- mutation log written to $LOG ---"
