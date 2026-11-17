// bench for flow.hpp: plain vs capacity-scaled, on the graph families that matter.
// Both variants see the SAME graph object and the flows are compared, so a "faster" column that
// solved an easier instance is impossible.
// Build: clang++ -std=c++17 -O2 -I .. bench_flow.cpp -o /tmp/bench_flow && /tmp/bench_flow
#include "flow.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <random>

using ll = long long;
static mt19937_64 rng(4242);
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

struct G { int n, s, t; vector<array<ll, 3>> es; };

static G random_sparse(int n, int m) { G g{n, 0, n - 1};
    for (int i = 0; i < m; i++) { int u = rng() % n, v = rng() % n; if (u != v) g.es.push_back({u, v, 1 + (ll)(rng() % 1000000000)}); } return g; }
static G unit_bip(int L, int R, int m) { G g{L + R + 2, L + R, L + R + 1};
    for (int i = 0; i < L; i++) g.es.push_back({g.s, i, 1});
    for (int j = 0; j < R; j++) g.es.push_back({L + j, g.t, 1});
    for (int k = 0; k < m; k++) g.es.push_back({ll(rng() % L), ll(L) + ll(rng() % R), 1}); return g; }
static G dense(int n) { G g{n, 0, n - 1};
    for (int u = 0; u < n; u++) for (int v = 0; v < n; v++) if (u != v) g.es.push_back({u, v, 1 + (ll)(rng() % 1000000000)}); return g; }
static G layered(int layers, int w) { G g{layers * w + 2, layers * w, layers * w + 1};
    for (int i = 0; i < w; i++) g.es.push_back({g.s, i, 1000000000});                       // super source
    for (int i = 0; i < w; i++) g.es.push_back({(ll)(layers - 1) * w + i, g.t, 1000000000}); // super sink
    for (int l = 0; l + 1 < layers; l++) for (int i = 0; i < w; i++) for (int k = 0; k < 3; k++)
        g.es.push_back({l * w + i, (l + 1) * w + (ll)(rng() % w), 1 + (ll)(rng() % 1000000000)});
    return g; }
static G chain_adv(int n) { G g{n, 0, n - 1};        // wide chain + cheap shortcuts = scaling bait
    for (int i = 0; i + 1 < n; i++) g.es.push_back({i, i + 1, 1000000000});
    for (int i = 0; i + 1 < n; i++) g.es.push_back({i, i + 1 + (ll)(rng() % (n - i - 1)), 1 + (ll)(rng() % 1000)});
    return g; }

static void run(const char *name, const G &g, bool scale, int reps, ll &f, double &best) {
    best = 1e18;
    for (int r = 0; r < reps; r++) {
        Dinic d(g.n);
        for (auto &e : g.es) d.addEdge(e[0], e[1], e[2]);
        double t0 = now(); f = d.calc(g.s, g.t, numeric_limits<ll>::max(), scale); best = min(best, (now() - t0) * 1e3);
    }
}

static void cmp(const char *name, const G &g, int reps, bool doPlain = true) {
    ll fp = 0, fs = 0; double bp = 1e18, bs = 1e18;
    for (int r = 0; r < reps; r++) {                     // interleave, so thermal drift hits both
        if (doPlain) { ll f; double t; run(name, g, false, 1, f, t); fp = f; bp = min(bp, t); }
        { ll f; double t; run(name, g, true, 1, f, t); fs = f; bs = min(bs, t); }
    }
    if (doPlain)
        printf("%-28s plain %8.1f ms   scaled %8.1f ms   %s   flow=%lld\n", name, bp, bs,
               fp == fs ? "same" : "MISMATCH", fp);
    else
        printf("%-28s plain %8s      scaled %8.1f ms                      flow=%lld\n", name, "-", bs, fs);
    fflush(stdout);
}

int main() {
    G r = random_sparse(100000, 1000000); cmp("random sparse 1e5/1e6", r, 5);
    G b = unit_bip(100000, 100000, 200000); cmp("unit bip 1e5+1e5/2e5", b, 5);
    G d = dense(1500); cmp("dense n=1500", d, 3);
    G l = layered(10, 20000); cmp("layered 10x2e4", l, 3);
    G a = chain_adv(10000); cmp("chain+shortcuts n=1e4", a, 1);
    G a2 = chain_adv(100000); cmp("chain+shortcuts n=1e5", a2, 1, false);
    return 0;
}
