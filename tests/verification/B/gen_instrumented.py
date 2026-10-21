#!/usr/bin/env python3
"""Generate instrumented COPIES of the two headers (originals untouched).

Every t[...] / lz[...] access in the copies is wrapped in a recorder that keeps
the maximum node index ever touched, so a test can compare it against the
4n+5 storage capacity.
"""
import os
import re

LIB = "/Users/lollo/Desktop/Programmi/C++/libraries"
OUT = "/Users/lollo/.hermes/cache/scratch/verify_segtree/B/inst"
os.makedirs(OUT, exist_ok=True)

REC = """
struct IdxRec {
    static int& mx() { static int m = 0; return m; }
    static int rec(int i) { if (i > mx()) mx() = i; return i; }
};
"""

def instrument(src, dst, cls_old, cls_new, vecs):
    s = open(os.path.join(LIB, src)).read()
    s = s.replace("#pragma once", "#pragma once\n" + REC, 1)
    s = s.replace(cls_old, cls_new)  # all occurrences incl. constructor names
    for v in vecs:
        # t[i], t[i << 1], t[i << 1 | 1]  ->  (IdxRec::rec(idx), t[idx])
        s = re.sub(r"(?<![A-Za-z_0-9])" + v + r"\[([^\]]+)\]",
                   lambda m: f"(IdxRec::rec({m.group(1)}), {v}[{m.group(1)}])", s)
    open(os.path.join(OUT, dst), "w").write(s)
    print("wrote", os.path.join(OUT, dst), "accesses instrumented")

instrument("seg.hpp", "seg_inst.hpp", "SegTree", "SegTreeInst", ["t"])
instrument("lazy_seg.hpp", "lazy_seg_inst.hpp", "LazySegTree", "LazySegTreeInst", ["t", "lz"])
