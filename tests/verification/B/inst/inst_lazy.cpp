// inst_lazy.cpp — record the maximum node index touched by LazySegTree (both
// the t[] and lz[] arrays) over a sweep of n, vs the 4n+5 storage capacity.
#include "lazy_seg_inst.hpp"

#include <algorithm>
#include <cstdio>
#include <random>
#include <vector>

static std::mt19937_64 RNG(777777);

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

int main() {
    double worst_ratio = 0;
    int worst_n = -1, worst_idx = -1;
    int global_max_idx = -1, global_max_n = -1;
    for (int n = 1; n <= 600; ++n) {
        IdxRec::mx() = 0;
        std::vector<Sum> a(n);
        for (auto& x : a) x.sum = (long long)(RNG() % 5);
        LazySegTreeInst<Sum, AddTag> t(a);
        std::vector<Sum> b = a;
        long long total = 0;
        for (auto& x : b) total += x.sum;
        for (int op = 0; op < 80; ++op) {
            int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
            if (l > r) std::swap(l, r);
            long long X = (long long)(RNG() % (total + 2));
            switch (RNG() % 6) {
                case 0:
                    t.apply(l, r, AddTag{(long long)(RNG() % 4)});
                    break;
                case 1:
                    t.apply((int)(RNG() % n), AddTag{(long long)(RNG() % 4)});
                    break;
                case 2:
                    (void)t.prod(l, r);
                    break;
                case 3:
                    t.set((int)(RNG() % n), Sum{(long long)(RNG() % 5)});
                    break;
                case 4:
                    (void)t.max_right(l, [X](Sum x) { return x.sum <= X; });
                    break;
                default:
                    (void)t.min_left(r, [X](Sum x) { return x.sum <= X; });
                    break;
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
    std::printf("inst_lazy: n=1..600 random ops (t[] and lz[] accesses), no access >= 4n+5.\n");
    std::printf("  worst fraction of capacity used: n=%d, max index %d of %d (%.4f)\n",
                worst_n, worst_idx, 4 * worst_n + 5, worst_ratio);
    std::printf("  largest absolute index touched: %d (n=%d, capacity %d)\n",
                global_max_idx, global_max_n, 4 * global_max_n + 5);
    return 0;
}
