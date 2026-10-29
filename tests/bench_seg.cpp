// bench_seg.cpp — the segment tree pair on identical random workloads.
// Build: clang++ -std=c++17 -O2 -I .. bench_seg.cpp -o bench_seg            (recursive, seg.hpp)
//        clang++ -std=c++17 -O2 -DSEG_FAST -I .. bench_seg.cpp -o bench_seg_fast
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <vector>

#ifdef SEG_FAST
#include "seg_fast.hpp"
#define WHICH "seg_fast.hpp (iterative)"
#else
#include "seg.hpp"
#define WHICH "seg.hpp (recursive)"
#endif
#ifdef LAZY_FAST
#include "lazy_seg_fast.hpp"
#define LWHICH "lazy_seg_fast.hpp (iterative)"
#else
#include "lazy_seg.hpp"
#define LWHICH "lazy_seg.hpp (recursive)"
#endif

using namespace std;
using Clock = chrono::steady_clock;
static volatile long long SINK = 0;

static double ms_best3(const function<void()> &f) {
    double best = 1e30;
    for (int r = 0; r < 3; r++) {
        auto t0 = Clock::now();
        f();
        auto t1 = Clock::now();
        best = min(best, double(chrono::duration_cast<chrono::nanoseconds>(t1 - t0).count()) / 1e6);
    }
    return best;
}

struct Sum {
    long long s = 0;
    static Sum e() { return {0}; }
    Sum operator+(const Sum &o) const { return {s + o.s}; }
};
struct Min {
    long long m;
    static Min e() { return {(long long)4e18}; }
    Min operator+(const Min &o) const { return {min(m, o.m)}; }
};

// lazy: range add on a sum. Note the contract: map() lives on Info, and its bounds are half-open.
struct Add;
struct LSum {
    long long s = 0, len = 0;
    static LSum e() { return {0, 0}; }
    static LSum map(const Add &f, const LSum &x, int l, int r);
    LSum operator+(const LSum &o) const { return {s + o.s, len + o.len}; }
};
struct Add {
    long long v = 0;
    static Add id() { return {0}; }
    static Add compose(const Add &f, const Add &g) { return {f.v + g.v}; }
};
LSum LSum::map(const Add &f, const LSum &x, int l, int r) { return {x.s + f.v * (r - l), x.len}; }

int main() {
    mt19937_64 rng(20261029ULL);
    const int Q = 200000;
    printf("%s\n", WHICH);
    printf("  %10s %12s %12s   %s\n", "n", "sum tree ms", "min tree ms", "ns per op (sum)");
    for (int n : {200000, 2000000}) {
        vector<long long> v(n);
        for (auto &x : v) x = (long long)(rng() % 1000000);
        // pre-generate the operation stream so both variants do identical work
        vector<int> opType(Q), opA(Q), opB(Q);
        for (int i = 0; i < Q; i++) { opType[i] = int(rng() % 3); opA[i] = int(rng() % n); opB[i] = int(rng() % n); }
        Sum *pt = nullptr;
        (void)pt;
        double ts = ms_best3([&] {
            SegTree<Sum> t(v.size());
            for (int i = 0; i < n; i++) t.set(i, {v[i]});
            long long acc = 0;
            for (int i = 0; i < Q; i++) {
                int l = min(opA[i], opB[i]), r = max(opA[i], opB[i]) + 1;
                if (opType[i] == 0) t.set(opA[i], {v[opA[i]] + i});
                else acc += t.prod(l, r).s;
            }
            SINK = acc;
        });
        double tm = ms_best3([&] {
            SegTree<Min> t(v.size());
            for (int i = 0; i < n; i++) t.set(i, {v[i]});
            long long acc = 0;
            for (int i = 0; i < Q; i++) {
                int l = min(opA[i], opB[i]), r = max(opA[i], opB[i]) + 1;
                if (opType[i] == 0) t.set(opA[i], {v[opA[i]] + i});
                else acc += t.prod(l, r).m;
            }
            SINK = acc;
        });
        printf("  %10d %12.1f %12.1f   %10.1f\n", n, ts, tm, ts * 1e6 / Q);
        if (n == 200000) {                       // split the mixed workload into its two halves
            double tq = ms_best3([&] {
                SegTree<Sum> t(v.size());
                for (int i = 0; i < n; i++) t.set(i, {v[i]});
                long long acc = 0;
                for (int i = 0; i < Q; i++) {
                    int l = min(opA[i], opB[i]), r = max(opA[i], opB[i]) + 1;
                    acc += t.prod(l, r).s;
                }
                SINK = acc;
            });
            double tu = ms_best3([&] {
                SegTree<Sum> t(v.size());
                for (int i = 0; i < n; i++) t.set(i, {v[i]});
                for (int i = 0; i < Q; i++) t.set(opA[i], {v[opA[i]] + i});
                SINK = t.all_prod().s;
            });
            printf("  %10s %12.1f %12s   queries only\n", "", tq, "");
            printf("  %10s %12s %12.1f   point updates only\n", "", "", tu);
        }
    }

    printf("\n%s\n", LWHICH);
    printf("  %10s %14s %s\n", "n", "range add+sum", "ns per op");
    for (int n : {200000, 2000000}) {
        vector<long long> v(n);
        for (auto &x : v) x = (long long)(rng() % 1000000);
        vector<int> opType(Q), opA(Q), opB(Q), opV(Q);
        for (int i = 0; i < Q; i++) { opType[i] = int(rng() % 2); opA[i] = int(rng() % n); opB[i] = int(rng() % n); opV[i] = int(rng() % 1000); }
        double t = ms_best3([&] {
            vector<LSum> init(n);
            for (int i = 0; i < n; i++) init[i] = {v[i], 1};
            LazySegTree<LSum, Add> t(init);
            long long acc = 0;
            for (int i = 0; i < Q; i++) {
                int l = min(opA[i], opB[i]), r = max(opA[i], opB[i]) + 1;
                if (opType[i] == 0) t.apply(l, r, {opV[i]});
                else acc += t.prod(l, r).s;
            }
            SINK = acc;
        });
        printf("  %10d %12.1f ms   %10.1f\n", n, t, t * 1e6 / Q);
    }
    printf("\nchecksum %lld\n", (long long)SINK);
    return 0;
}
