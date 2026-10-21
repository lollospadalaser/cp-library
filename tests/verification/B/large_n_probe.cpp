// large_n_probe.cpp — n = 100000 with ASan+UBSan: prod vs prefix sums,
// searches vs linear scan, lazy applies vs rebuilt prefix sums.
#include "lazy_seg.hpp"
#include "seg.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

static std::mt19937_64 RNG(0xABCDEF12ull);
#define CK(cond, ...)                                                          \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::printf("FAIL(%d) ", __LINE__);                                \
            std::printf(__VA_ARGS__);                                          \
            std::printf("\n");                                                 \
            return 1;                                                          \
        }                                                                      \
    } while (0)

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

int main() {
    const int n = 100000;
    std::vector<long long> raw(n);
    for (auto& v : raw) v = (long long)(RNG() % 3);

    std::vector<SSum> a(n);
    for (int i = 0; i < n; ++i) a[i] = {raw[i]};
    SegTree<SSum> t(a);
    std::vector<long long> pre(n + 1, 0);
    for (int i = 0; i < n; ++i) pre[i + 1] = pre[i] + raw[i];

    for (int s = 0; s < 200; ++s) {
        int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
        if (l > r) std::swap(l, r);
        CK(t.prod(l, r).sum == pre[r] - pre[l], "large prod l=%d r=%d", l, r);
    }
    for (int s = 0; s < 40; ++s) {
        int l = (int)(RNG() % (n + 1));
        long long X = (long long)(RNG() % (pre[n] + 2));
        {
            auto f = [X](SSum x) { return x.sum <= X; };
            long long acc = 0;
            int exp = l;
            while (exp < n && acc + raw[exp] <= X) { acc += raw[exp]; ++exp; }
            CK(t.max_right(l, f) == exp, "large max_right l=%d X=%lld", l, X);
        }
        {
            auto f = [X](SSum x) { return x.sum <= X; };
            long long acc = 0;
            int exp = l;
            while (exp > 0 && raw[exp - 1] + acc <= X) { --exp; acc += raw[exp]; }
            CK(t.min_left(l, f) == exp, "large min_left r=%d X=%lld", l, X);
        }
    }
    for (int s = 0; s < 50; ++s) {
        int p = (int)(RNG() % n);
        long long v = (long long)(RNG() % 7);
        t.set(p, {v});
        raw[p] = v;
        for (int i = p; i < n; ++i) pre[i + 1] = pre[i] + raw[i];
        CK(t.get(p).sum == v && t.all_prod().sum == pre[n], "large set p=%d", p);
    }

    // -------- lazy, same size
    std::vector<Sum> a2(n);
    for (int i = 0; i < n; ++i) a2[i] = {raw[i]};
    LazySegTree<Sum, AddTag> lt(a2);
    std::vector<long long> rw(n);
    for (int i = 0; i < n; ++i) rw[i] = raw[i];
    std::vector<long long> pr(n + 1, 0);
    for (int i = 0; i < n; ++i) pr[i + 1] = pr[i] + rw[i];
    for (int s = 0; s < 30; ++s) {
        int l = (int)(RNG() % (n + 1)), r = (int)(RNG() % (n + 1));
        if (l > r) std::swap(l, r);
        long long v = (long long)(RNG() % 4);
        lt.apply(l, r, AddTag{v});
        for (int i = l; i < r; ++i) rw[i] += v;
        for (int i = l; i < n; ++i) pr[i + 1] = pr[i] + rw[i];
        CK(lt.prod(l, r).sum == pr[r] - pr[l], "large lazy prod s=%d", s);
        int p = (int)(RNG() % n);
        CK(lt.get(p).sum == rw[p], "large lazy get s=%d p=%d", s, p);
        CK(lt.all_prod().sum == pr[n], "large lazy all_prod s=%d", s);
        long long X = (long long)(RNG() % (pr[n] + 2));
        auto f = [X](Sum x) { return x.sum <= X; };
        long long acc = 0;
        int exp = l;
        while (exp < n && acc + rw[exp] <= X) { acc += rw[exp]; ++exp; }
        CK(lt.max_right(l, f) == exp, "large lazy max_right s=%d", s);
    }
    std::printf("large_n_probe: n=100000 OK\n");
    return 0;
}
