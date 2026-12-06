// Complete example: PLAIN segtree for point additions + range maximum queries.
//
// Input:
//   n q
//   a[0] ... a[n-1]
//   q lines:  "1 p x"  -> a[p] += x       (single addition)
//             "2 l r"  -> max of a[l..r)   (0-based half-open: r excluded)
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_max.cpp -o ex
#include "seg.hpp"
#include <algorithm>
#include <cstdio>

struct MaxInfo {
    long long m = (long long)-4e18;                            // -INF
    static MaxInfo e() { return {(long long)-4e18}; }          // identity of max: max(-INF, x) = x
    MaxInfo operator+(const MaxInfo& o) const { return {std::max(m, o.m)}; }   // merge = max
};

int main() {
    int n, q;
    std::scanf("%d %d", &n, &q);
    vector<MaxInfo> a(n);
    for (auto& x : a) std::scanf("%lld", &x.m);

    segtree<MaxInfo> seg(a);                    // build, O(n)

    while (q--) {
        int op;
        std::scanf("%d", &op);
        if (op == 1) {
            int p; long long x;
            std::scanf("%d %lld", &p, &x);
            seg.set(p, {seg.get(p).m + x});     // "a[p] += x" = read, add, write back
        } else {
            int l, r;
            std::scanf("%d %d", &l, &r);
            std::printf("%lld\n", seg.prod(l, r).m);   // max of a[l..r)
        }
    }
    return 0;
}
