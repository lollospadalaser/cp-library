// Is "point add" slower on the plain tree (set(get(p)+x), two descents) than on the
// lazy tree (apply(p, {x}), one descent)?  Measured, same op sequence, checksums compared.
// Build: clang++ -std=c++17 -O2 -I .. bench_add.cpp -o bench_add && ./bench_add
#include "seg.hpp"
#include "lazy_seg.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

struct MaxInfo {                       // plain tree: max
    long long m = (long long)-4e18;
    static MaxInfo e() { return {(long long)-4e18}; }
    MaxInfo operator+(const MaxInfo& o) const { return {std::max(m, o.m)}; }
};

struct AddTag {                        // lazy tree: add tag
    long long a = 0;
    static AddTag id() { return {}; }
    static AddTag compose(const AddTag& f, const AddTag& g) { return {f.a + g.a}; }
};
struct MaxInfoL {                      // lazy tree info: max, with add tag
    long long m = (long long)-4e18;
    static MaxInfoL e() { return {(long long)-4e18}; }
    MaxInfoL operator+(const MaxInfoL& o) const { return {std::max(m, o.m)}; }
    static MaxInfoL map(const AddTag& f, const MaxInfoL& x, int, int) { return {x.m + f.a}; }
};

int main() {
    for (int cfg = 0; cfg < 2; ++cfg) {
        int N = cfg == 0 ? 200000 : 1000000;
        int Q = N;
        std::mt19937_64 rng(11);
        std::vector<char> type(Q);
        std::vector<int> L(Q), R(Q);
        std::vector<long long> C(Q);
        for (int i = 0; i < Q; ++i) {
            type[i] = (char)(rng() % 2);                     // 0 = point add, 1 = range max
            int l = (int)(rng() % (unsigned long long)(N + 1));
            int r = (int)(rng() % (unsigned long long)(N + 1));
            if (l > r) std::swap(l, r);
            L[i] = l % N; R[i] = r; C[i] = (long long)(rng() % 100);
        }
        std::vector<long long> v(N);
        for (auto& x : v) x = (long long)(rng() % 1000);

        auto run_plain = [&]() {
            std::vector<MaxInfo> a(N);
            for (int i = 0; i < N; ++i) a[i] = MaxInfo{v[i]};
            SegTree<MaxInfo> t(a);
            long long sink = 0;
            for (int i = 0; i < Q; ++i) {
                if (type[i] == 0) t.set(L[i], {t.get(L[i]).m + C[i]});
                else sink += t.prod(L[i], R[i]).m;
            }
            return sink;
        };
        auto run_lazy = [&]() {
            std::vector<MaxInfoL> a(N);
            for (int i = 0; i < N; ++i) a[i] = MaxInfoL{v[i]};
            LazySegTree<MaxInfoL, AddTag> t(a);
            long long sink = 0;
            for (int i = 0; i < Q; ++i) {
                if (type[i] == 0) t.apply(L[i], {C[i]});
                else sink += t.prod(L[i], R[i]).m;
            }
            return sink;
        };

        long long s1 = 0, s2 = 0, t1 = -1, t2 = -1;
        for (int rep = 0; rep < 3; ++rep) {
            auto b0 = std::chrono::steady_clock::now();
            long long s = run_plain();
            auto b1 = std::chrono::steady_clock::now();
            long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(b1 - b0).count();
            t1 = (t1 < 0) ? ms : std::min(t1, ms);
            if (rep == 0) s1 = s;

            b0 = std::chrono::steady_clock::now();
            s = run_lazy();
            b1 = std::chrono::steady_clock::now();
            ms = std::chrono::duration_cast<std::chrono::milliseconds>(b1 - b0).count();
            t2 = (t2 < 0) ? ms : std::min(t2, ms);
            if (rep == 0) s2 = s;
        }
        std::printf("n=%d q=%d (half point-adds, half range-max queries)\n", N, Q);
        std::printf("  plain  set(get+x) : %lld ms\n", t1);
        std::printf("  lazy   apply(p,x): %lld ms\n", t2);
        if (s1 != s2) std::printf("  CHECKSUM MISMATCH %lld vs %lld\n", s1, s2);
        else std::printf("  checksums match (%lld)\n", s1);
    }
    return 0;
}
