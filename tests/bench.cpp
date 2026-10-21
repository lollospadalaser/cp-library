// bench.cpp — recursive LazySegTree (lazy_seg.hpp) vs iterative ACL-style
// segment tree, on range-add + range-sum. Both run the exact same op
// sequence; results are cross-checked against each other.
// Build: clang++ -std=c++17 -O2 -I .. bench.cpp -o bench
#include "lazy_seg.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <utility>
#include <vector>

// ----- recursive (our library) -----
struct BAddTag {
    long long add = 0;
    static BAddTag id() { return {}; }
    static BAddTag compose(const BAddTag& f, const BAddTag& g) { return {f.add + g.add}; }
};
struct BSum {
    long long sum = 0;
    static BSum e() { return {}; }
    BSum operator+(const BSum& o) const { return {sum + o.sum}; }
    static BSum map(const BAddTag& f, const BSum& x, int l, int r) {
        return {x.sum + f.add * (r - l)};
    }
};

// ----- iterative (ACL lazy_segtree, adapted) -----
struct IterTree {
    using S = std::pair<long long, int>;  // {sum, count}
    int n, lg;
    std::size_t size;
    std::vector<S> d;
    std::vector<long long> lz;

    explicit IterTree(const std::vector<long long>& v) {
        n = (int)v.size();
        size = 1; lg = 0;
        while (size < (std::size_t)n) { size <<= 1; ++lg; }
        d.assign(2 * size, S{0, 0});
        for (int i = 0; i < n; ++i) d[size + i] = S{v[i], 1};
        for (std::size_t i = size - 1; i >= 1; --i)
            d[i] = S{d[2 * i].first + d[2 * i + 1].first, d[2 * i].second + d[2 * i + 1].second};
        lz.assign(size, 0);
    }
    void pull(std::size_t k) {
        d[k] = S{d[2 * k].first + d[2 * k + 1].first, d[2 * k].second + d[2 * k + 1].second};
    }
    void all_apply(std::size_t k, long long f) {
        d[k].first += f * d[k].second;
        if (k < size) lz[k] += f;
    }
    void push(std::size_t k) {
        all_apply(2 * k, lz[k]);
        all_apply(2 * k + 1, lz[k]);
        lz[k] = 0;
    }
    void apply(int l, int r, long long f) {
        if (l == r) return;
        std::size_t L = (std::size_t)(l) + size, R = (std::size_t)(r) + size;
        for (int i = lg; i >= 1; --i) {
            if (((L >> i) << i) != L) push(L >> i);
            if (((R >> i) << i) != R) push((R - 1) >> i);
        }
        {
            std::size_t l2 = L, r2 = R;
            while (l2 < r2) {
                if (l2 & 1) all_apply(l2++, f);
                if (r2 & 1) all_apply(--r2, f);
                l2 >>= 1; r2 >>= 1;
            }
        }
        for (int i = 1; i <= lg; ++i) {
            if (((L >> i) << i) != L) pull(L >> i);
            if (((R >> i) << i) != R) pull((R - 1) >> i);
        }
    }
    long long prod(int l, int r) {
        long long res = 0;
        std::size_t L = (std::size_t)(l) + size, R = (std::size_t)(r) + size;
        for (int i = lg; i >= 1; --i) {
            if (((L >> i) << i) != L) push(L >> i);
            if (((R >> i) << i) != R) push((R - 1) >> i);
        }
        for (; L < R; L >>= 1, R >>= 1) {
            if (L & 1) res += d[L++].first;
            if (R & 1) res += d[--R].first;
        }
        return res;
    }
};

int main() {
    for (int cfg = 0; cfg < 2; ++cfg) {
        int N = cfg == 0 ? 200000 : 1000000;
        int Q = N;
        std::mt19937_64 rng(7);
        std::vector<char> type(Q);
        std::vector<int> L(Q), R(Q);
        std::vector<long long> C(Q);
        for (int i = 0; i < Q; ++i) {
            type[i] = (char)(rng() % 2);
            int l = (int)(rng() % (unsigned long long)(N + 1));
            int r = (int)(rng() % (unsigned long long)(N + 1));
            if (l > r) std::swap(l, r);
            L[i] = l; R[i] = r; C[i] = (long long)(rng() % 100);
        }
        std::vector<long long> v(N);
        for (auto& x : v) x = (long long)(rng() % 10);

        long long rec = -1, itr = -1, rec_sink = 0, itr_sink = 0;
        for (int rep = 0; rep < 3; ++rep) {
            {
                std::vector<BSum> iv(N);
                for (int i = 0; i < N; ++i) iv[i] = BSum{v[i]};
                LazySegTree<BSum, BAddTag> t(iv);
                auto t0 = std::chrono::steady_clock::now();
                long long sink = 0;
                for (int i = 0; i < Q; ++i) {
                    if (type[i] == 0) t.apply(L[i], R[i], BAddTag{C[i]});
                    else sink += t.prod(L[i], R[i]).sum;
                }
                auto t1 = std::chrono::steady_clock::now();
                long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
                rec = rec < 0 ? ms : std::min(rec, ms);
                if (rep == 0) rec_sink = sink;
            }
            {
                IterTree t(v);
                auto t0 = std::chrono::steady_clock::now();
                long long sink = 0;
                for (int i = 0; i < Q; ++i) {
                    if (type[i] == 0) t.apply(L[i], R[i], C[i]);
                    else sink += t.prod(L[i], R[i]);
                }
                auto t1 = std::chrono::steady_clock::now();
                long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
                itr = itr < 0 ? ms : std::min(itr, ms);
                if (rep == 0) itr_sink = sink;
            }
        }
        if (rec_sink != itr_sink)
            std::printf("CHECKSUM MISMATCH! %lld vs %lld\n", rec_sink, itr_sink);
        else
            std::printf("checksums match (%lld)\n", rec_sink);
        std::printf("n=%d q=%d : recursive %lld ms | iterative %lld ms  (best of 3)\n", N, Q, rec, itr);
    }
    return 0;
}
