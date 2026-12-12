// bench for euler.hpp vs KACTL's EulerWalk pasted verbatim, same graphs, answers compared.
// Build: clang++ -std=c++17 -O2 -I .. bench_euler.cpp -o /tmp/bench_euler && /tmp/bench_euler
#include <chrono>
#include <cstdio>
#include <random>
#include "euler.hpp"

#define sz(x) (int)(x).size()   // macros.hpp no longer defines it; KACTL's EulerWalk below needs it

// ---- KACTL content/graph/EulerWalk.h, verbatim (its types happen to match macros.hpp)
vi eulerWalk(vector<vector<pi>> &gr, int nedges, int src = 0){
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

static double now(){ return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static mt19937 rng(2024);

struct G { int n; vpi es; };

// union of random cycles: every degree even, so a circuit exists
static G cycles(int n, int m){
    G g{n, {}};
    while (sz(g.es) < m) {
        int len = 2 + rng() % 12, v = rng() % n, first = v;
        for (int k = 0; k < len; k++) { int u = rng() % n; g.es.pb({v, u}), g.es.pb({u, v}), v = u; }
        if (v != first) g.es.pb({v, first}), g.es.pb({first, v});
    }
    g.es.resize(m + m % 2);
    return g;
}
static G path(int n){ G g{n, {}}; for (int i = 0; i + 1 < n; i++) g.es.pb({i, i + 1}); return g; }
static G triangles(int cnt){ G g{3 * cnt, {}};
    for (int t = 0; t < cnt; t++) { int b = 3 * t; g.es.pb({b, b + 1}), g.es.pb({b + 1, b + 2}), g.es.pb({b + 2, b}); }
    return g; }

static int pick(const G &g){                   // a legal start: an end if the trail is open
    vi bal(g.n, 0);
    for (auto &e : g.es) bal[e.first]++, bal[e.second]++;
    rep(v, g.n) if (bal[v] & 1) return v;
    rep(v, g.n) if (bal[v]) return v;
    return 0;
}

static void run(const char *name, const G &g, bool withKACTL = true){
    euler E(g.n, false);
    for (auto &e : g.es) E.addEdge(e.first, e.second);
    double t0 = now();
    vi t = E.tour(pick(g));
    double mine = (now() - t0) * 1e3;

    double kactl = -1; size_t klen = 0;
    if (withKACTL) {
        vector<vector<pi>> gr(g.n);
        rep(i, sz(g.es)) gr[g.es[i].first].pb({g.es[i].second, i}), gr[g.es[i].second].pb({g.es[i].first, i});
        t0 = now();
        auto r = eulerWalk(gr, sz(g.es), g.es[0].first);
        kactl = (now() - t0) * 1e3;
        klen = r.size();
    }
    printf("%-26s m=%-8d tour %7.1f ms (%7d ids) | KACTL %7.1f ms (%7zu verts) %s\n",
           name, sz(g.es), mine, sz(t), kactl, klen, withKACTL ? (klen == (size_t)sz(g.es) + 1 ? "KACTL ok" : "KACTL NONE") : "");
    fflush(stdout);
}

int main(){
    run("cycle multigraph 1e5/1e6", cycles(100000, 1000000));
    run("cycle multigraph 1e5/5e5", cycles(100000, 500000));
    run("path 1e6", path(1000000));
    run("1e5 triangles (1e5 comps)", triangles(100000), false);   // KACTL returns {} on disconnected input
    return 0;
}
