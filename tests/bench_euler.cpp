// bench for euler.hpp vs KACTL's EulerWalk pasted verbatim, same graphs, answers compared.
// Build: clang++ -std=c++17 -O2 -I .. bench_euler.cpp -o /tmp/bench_euler && /tmp/bench_euler
#include "euler.hpp"
#include <chrono>
#include <cstdio>
#include <random>

#define sz(x) (int)(x).size()
using vi = vector<int>;
using pii = pair<int, int>;

// ---- KACTL content/graph/EulerWalk.h, verbatim (needs vi/pii/sz/tie)
vi eulerWalk(vector<vector<pii>> &gr, int nedges, int src = 0) {
    int n = sz(gr);
    vi D(n), its(n), eu(nedges), ret, s = {src};
    D[src]++;
    while (!s.empty()) {
        int x = s.back(), y, e, &it = its[x], end = sz(gr[x]);
        if (it == end) { ret.push_back(x); s.pop_back(); continue; }
        tie(y, e) = gr[x][it++];
        if (!eu[e]) { D[x]--, D[y]++; eu[e] = 1; s.push_back(y); }
    }
    for (int x : D) if (x < 0 || sz(ret) != nedges + 1) return {};
    return {ret.rbegin(), ret.rend()};
}

static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static mt19937 rng(2024);

struct G { int n; vector<array<int, 2>> es; };

// union of random cycles: every degree even, so a circuit exists
static G cycles(int n, int m) {
    G g{n, {}};
    while ((int)g.es.size() < m) {
        int len = 2 + rng() % 12, v = rng() % n, first = v;
        for (int k = 0; k < len; k++) { int u = rng() % n; g.es.push_back({v, u}); g.es.push_back({u, v}); v = u; }
        if (v != first) { g.es.push_back({v, first}); g.es.push_back({first, v}); }
    }
    g.es.resize(m + m % 2);
    return g;
}
static G path(int n) { G g{n, {}}; for (int i = 0; i + 1 < n; i++) g.es.push_back({i, i + 1}); return g; }
static G triangles(int cnt) { G g{3 * cnt, {}};
    for (int t = 0; t < cnt; t++) { int b = 3 * t; g.es.push_back({b, b + 1}); g.es.push_back({b + 1, b + 2}); g.es.push_back({b + 2, b}); }
    return g; }

static void run(const char *name, const G &g, bool withKACTL) {
    // mine
    Euler E(g.n, false);
    for (auto &e : g.es) E.addEdge(e[0], e[1]);
    double t0 = now();
    vector<int> t = E.tour();
    double mine = (now() - t0) * 1e3;
    auto parts = E.tours();                                  // second pass on a fresh object below
    Euler E2(g.n, false);
    for (auto &e : g.es) E2.addEdge(e[0], e[1]);
    t0 = now();
    auto all = E2.tours();
    double mineParts = (now() - t0) * 1e3;
    size_t covered = 0; for (auto &p : all) covered += p.size();

    double kactl = -1; size_t klen = 0;
    if (withKACTL) {
        vector<vector<pii>> gr(g.n);
        for (int i = 0; i < (int)g.es.size(); i++) {
            gr[g.es[i][0]].push_back({g.es[i][1], i});
            gr[g.es[i][1]].push_back({g.es[i][0], i});
        }
        t0 = now();
        auto r = eulerWalk(gr, g.es.size(), g.es[0][0]);
        kactl = (now() - t0) * 1e3;
        klen = r.size();
    }
    printf("%-26s m=%-8zu tour %7.1f ms (%zu ids) | tours %7.1f ms (%zu ids, %zu parts) | KACTL %7.1f ms (%zu verts) %s\n",
           name, g.es.size(), mine, t.size(), mineParts, covered, all.size(), kactl, klen,
           withKACTL ? (klen == g.es.size() + 1 ? "KACTL ok" : "KACTL NONE") : "");
    fflush(stdout);
}

int main() {
    run("cycle multigraph 1e5/1e6", cycles(100000, 1000000), true);
    run("cycle multigraph 1e5/5e5", cycles(100000, 500000), true);
    run("path 1e6", path(1000000), true);
    run("1e5 triangles (1e5 comps)", triangles(100000), false);   // KACTL returns {} on disconnected input
    run("1000 triangles", triangles(1000), false);
    return 0;
}
