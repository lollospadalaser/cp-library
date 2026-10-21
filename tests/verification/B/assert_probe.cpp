// assert_probe.cpp — checks that documented precondition violations abort
// (asserts must be live; compiled WITHOUT -DNDEBUG, like the standard build).
// Usage: ./assert_probe <case>   (exit 134 = SIGABRT = assert fired)
#include "lazy_seg.hpp"
#include "seg.hpp"

#include <cstdio>
#include <cstdlib>
#include <vector>

struct SSum {
    long long sum = 0;
    static SSum e() { return {}; }
    SSum operator+(const SSum& o) const { return {sum + o.sum}; }
};
struct AddTag {
    long long add = 0;
    static AddTag id() { return {}; }
    static AddTag compose(const AddTag& f, const AddTag& g) { return {f.add + g.add}; }
};
struct Sum {
    long long sum = 0;
    static Sum e() { return {}; }
    Sum operator+(const Sum& o) const { return {sum + o.sum}; }
    static Sum map(const AddTag& f, const Sum& x, int l, int r) {
        return {x.sum + f.add * (r - l + 1)};
    }
};

int main(int argc, char** argv) {
    if (argc < 2) return 2;
    int w = std::atoi(argv[1]);
    std::vector<SSum> a3 = {{1}, {2}, {3}};
    std::vector<Sum> a3l = {{1}, {2}, {3}};
    SegTree<SSum> t(a3);
    LazySegTree<Sum, AddTag> lt(a3l);
    switch (w) {
        case 0: (void)t.prod(3, 2); break;                                     // l > r
        case 1: (void)t.prod(0, 4); break;                                     // r > n
        case 2: (void)t.prod(-1, 2); break;                                    // l < 0
        case 3: t.set(3, {1}); break;                                          // p == n
        case 4: t.set(-1, {1}); break;                                         // p < 0
        case 5: (void)t.get(3); break;                                         // p == n
        case 6: (void)t.max_right(4, [](SSum x) { return x.sum <= 1; }); break;  // l > n
        case 7: (void)t.min_left(4, [](SSum x) { return x.sum <= 1; }); break;   // r > n
        case 8: (void)t.max_right(0, [](SSum) { return false; }); break;         // f(e()) false
        case 9: (void)lt.prod(2, 1); break;                                    // l > r
        case 10: (void)lt.prod(0, 4); break;                                   // r > n
        case 11: lt.apply(3, 2, AddTag{1}); break;                             // l > r
        case 12: lt.apply(0, 4, AddTag{1}); break;                             // r > n
        case 13: lt.apply(3, AddTag{1}); break;                                // point p == n
        case 14: lt.set(-1, {1}); break;                                       // p < 0
        case 15: (void)lt.get(3); break;                                       // p == n
        case 16: (void)lt.max_right(4, [](Sum x) { return x.sum <= 1; }); break; // l > n
        case 17: (void)lt.min_left(4, [](Sum x) { return x.sum <= 1; }); break;  // r > n
        case 18: (void)lt.max_right(0, [](Sum) { return false; }); break;        // f(e()) false
        case 19: { SegTree<SSum> z(0); (void)z; } break;                       // n = 0
        case 20: { LazySegTree<Sum, AddTag> z(0); (void)z; } break;            // n = 0
        case 21: { SegTree<SSum> z(std::vector<SSum>{}); (void)z; } break;     // empty vector
        case 22: { LazySegTree<Sum, AddTag> z(std::vector<Sum>{}); (void)z; } break;
        default: std::printf("unknown case\n"); return 2;
    }
    std::printf("NO-ABORT case=%d\n", w);
    return 0;
}
