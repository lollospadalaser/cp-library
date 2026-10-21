// inst_seg.cpp — record the maximum node index touched by the plain SegTree
// over a sweep of n, and compare it against the 4n+5 storage capacity.
#include "seg_inst.hpp"

#include <cstdio>
#include <random>
#include <vector>

static std::mt19937_64 RNG(424242);

struct SSum {
    long long sum = 0;
    static SSum e() { return {}; }
    SSum operator+(const SSum& o) const { return {sum + o.sum}; }
};

template <class T, class F>
static int bmax_right(const std::vector<T>& b, int l, F f) {
    T acc = T::e();
    for (int r = l; r < (int)b.size(); ++r) {
        if (!f(acc + b[r])) return r;
        acc = acc + b[r];
    }
    return (int)b.size();
}
template <class T, class F>
static int bmin_left(const std::vector<T>& b, int r, F f) {
    T acc = T::e();
    for (int l = r - 1; l >= 0; --l) {
        if (!f(b[l] + acc)) return l + 1;
        acc = b[l] + acc;
    }
    return 0;
}

int main() {
    double worst_ratio = 0;
    int worst_n = -1, worst_idx = -1;
    int global_max_idx = -1, global_max_n = -1;
    for (int n = 1; n <= 600; ++n) {
        IdxRec::mx() = 0;  // per-n tracking
        std::vector<SSum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 5);
        SegTreeInst<SSum> t(a);
        std::vector<SSum> b = a;
        long long total = 0;
        for (auto& x : b) total += x.sum;
        for (int op = 0; op < 80; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            long long X = (long long)(RNG() % (total + 2));
            switch (RNG() % 5) {
                case 0: (void)t.prod(l, r); break;
                case 1: t.set((int)(RNG() % n), SSum{(long long)(RNG() % 5)}); break;
                case 2: (void)t.get((int)(RNG() % n)); break;
                case 3: (void)t.max_right(l, [X](SSum x) { return x.sum <= X; }); break;
                default: (void)t.min_left(r, [X](SSum x) { return x.sum <= X; }); break;
            }
        }
        (void)t.all_prod();
        int used = IdxRec::mx();
        int cap = 4 * n + 5;  // valid indices: 0 .. cap-1
        if (used >= cap) {
            std::printf("OOB!! n=%d used index %d but capacity is %d\n", n, used, cap);
            return 1;
        }
        double ratio = (double)(used + 1) / (double)cap;
        if (ratio > worst_ratio) { worst_ratio = ratio; worst_n = n; worst_idx = used; }
        if (used > global_max_idx) { global_max_idx = used; global_max_n = n; }
    }
    std::printf("inst_seg: n=1..600 random ops, no access >= 4n+5.\n");
    std::printf("  worst fraction of capacity used: n=%d, max index %d of %d (%.4f)\n",
                worst_n, worst_idx, 4 * worst_n + 5, worst_ratio);
    std::printf("  largest absolute index touched: %d (n=%d, capacity %d)\n",
                global_max_idx, global_max_n, 4 * global_max_n + 5);
    return 0;
}
