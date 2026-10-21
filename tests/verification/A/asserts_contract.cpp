// asserts_contract.cpp - checks the documented out-of-range/edge contract:
// both trees must assert (SIGABRT) on bad bounds, n>=1, f(e())==false, etc.
// Each probe runs in a forked child so an abort does not kill the harness.
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

#include "lazy_seg.hpp"
#include "seg.hpp"

struct SInfo {
    long long v = 0;
    static SInfo e() { return {}; }
    SInfo operator+(const SInfo& o) const { return {v + o.v}; }
};

struct ATag {
    long long add = 0;
    static ATag id() { return {}; }
    static ATag compose(const ATag& f, const ATag& g) { return {f.add + g.add}; }
};

struct LInfo {
    long long v = 0;
    static LInfo e() { return {}; }
    LInfo operator+(const LInfo& o) const { return {v + o.v}; }
    static LInfo map(const ATag& f, const LInfo& x, int l, int r) { return {x.v + f.add * (r - l + 1)}; }
};

static int failures = 0;

template <class F>
static void expect_abort(const char* what, F f) {
    fflush(stdout);
    pid_t pid = fork();
    if (pid == 0) {
        // child: silence assert message noise
        if (!freopen("/dev/null", "w", stderr)) _exit(99);
        f();
        _exit(0);  // reached without aborting -> contract not enforced
    }
    int st = 0;
    waitpid(pid, &st, 0);
    bool aborted = WIFSIGNALED(st) && (WTERMSIG(st) == SIGABRT);
    std::printf("%s : %s\n", aborted ? "OK(abort)  " : "NO-ABORT!! ", what);
    if (!aborted) failures++;
}

int main() {
    std::vector<SInfo> a1 = {{1}, {2}, {3}};
    SegTree<SInfo> t(a1);
    auto always_true = [](const SInfo&) { return true; };

    expect_abort("SegTree(n=0) asserts n>=1", [] { SegTree<SInfo> t0(0); (void)t0; });
    expect_abort("SegTree.prod(-1,1)", [&] { (void)t.prod(-1, 1); });
    expect_abort("SegTree.prod(0,n+1)", [&] { (void)t.prod(0, 4); });
    expect_abort("SegTree.prod(l>r)", [&] { (void)t.prod(2, 1); });
    expect_abort("SegTree.set(n, x)", [&] { t.set(3, SInfo{9}); });
    expect_abort("SegTree.get(-1)", [&] { (void)t.get(-1); });
    expect_abort("SegTree.max_right(n+1, f)", [&] { (void)t.max_right(4, always_true); });
    expect_abort("SegTree.max_right(0, f(e)==false)", [&] {
        (void)t.max_right(0, [](const SInfo&) { return false; });
    });
    expect_abort("SegTree.min_left(-1, f)", [&] { (void)t.min_left(-1, always_true); });

    std::vector<LInfo> a2 = {{1}, {2}, {3}, {4}};
    LazySegTree<LInfo, ATag> lt(a2);
    expect_abort("LazySegTree(n=0) asserts n>=1", [] { LazySegTree<LInfo, ATag> l0(0); (void)l0; });
    expect_abort("LazySegTree.apply(l>r)", [&] { lt.apply(3, 1, ATag{5}); });
    expect_abort("LazySegTree.apply(r>n)", [&] { lt.apply(0, 5, ATag{5}); });
    expect_abort("LazySegTree.apply(p==n)", [&] { lt.apply(4, ATag{5}); });
    expect_abort("LazySegTree.prod(-1,2)", [&] { (void)lt.prod(-1, 2); });
    expect_abort("LazySegTree.set(n,x)", [&] { lt.set(4, LInfo{9}); });
    expect_abort("LazySegTree.max_right(n+1,f)", [&] { (void)lt.max_right(5, [](const LInfo&) { return true; }); });
    expect_abort("LazySegTree.min_left(n+1,f)", [&] { (void)lt.min_left(5, [](const LInfo&) { return true; }); });
    expect_abort("LazySegTree.min_left(0, f(e)==false)", [&] {
        (void)lt.min_left(0, [](const LInfo&) { return false; });
    });

    // in-range edges that must NOT abort
    std::printf("lazy prod(3,3)=%s (empty range)", lt.prod(3, 3).v == 0 ? "e OK" : "BAD");
    std::printf("\nmax_right(4)=%d min_left(0)=%d\n", lt.max_right(4, [](const LInfo&) { return true; }),
                lt.min_left(0, [](const LInfo&) { return true; }));

    if (failures) {
        std::printf("CONTRACT FAILURES: %d\n", failures);
        return 1;
    }
    std::printf("ALL CONTRACT CHECKS PASS\n");
    return 0;
}
