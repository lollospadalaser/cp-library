#pragma once
// Dinic max flow — one flat edge array, recursive blocking-flow dfs. O(V^2 E); O(E sqrt V) on
// unit networks (bipartite matching included, no Hopcroft-Karp needed).
//   calc(s, t)              max flow. Ends on a FAILED bfs, so the level array IS the min cut.
//   calc(s, t, lim)         stops once the flow reaches lim (returns min(maxflow, lim)).
//                           inCut() is INVALID after a limited call: that bfs SUCCEEDED.
//   calc(s, t, lim, true)   capacity scaling: 11.5 s -> 5 ms on adversarial wide-chain graphs,
//                           2-10x slower on dense/random ones (measured, see README.md).
//   flow(id)                net flow through the forward arc (oc - residual): in [0, cap] for a
//                           directed edge (rc = 0), in [-rc, cap] for an undirected one.
//   inCut(v)                v is on the source side of the min cut, after a full calc().
//   reset()                 zero all flows, keep the graph (Gomory-Hu: V-1 runs on one object).
// Capacities are long long throughout (an answer above 2^31 is normal: 999 * 1e9 on CSES 1694);
// negative caps, s/t out of range and c + rc > LLONG_MAX are caller bugs (debug assert), s == t
// returns 0. A true maxflow above LLONG_MAX saturates at LLONG_MAX instead of wrapping.
// calc() CONSUMES the graph: on a solved object a second calc returns the extra flow, not the flow
// (0 for the same pair) — call reset() before a different (s, t) or the same query again.
// The dfs recursion holds one augmenting path, so the stack needs V frames: measured 104 553 frames
// on an 8 MB stack at -O2 (87 128 at -O1, 74 679 at -O0), i.e. V <= 1e5 at -O2 locally and any V on a
// judge (Codeforces 256 MB, AtCoder 1 GB, Kattis/DOMjudge unlimited).

//min vertex cover for bipartite = !incut(L) ∪ incut(R)
//max antichain = nodes not in the vertex cover of the splitted graph
#include <algorithm>
#include <cassert>
#include <limits>
#include <vector>
using namespace std;

struct Dinic {
    using F = long long;
    struct E { int to; F c, oc; };      // c = residual capacity, oc = original capacity
    int n; vector<E> es; vector<vector<int>> g; vector<int> lvl, ptr;

    Dinic(int n) : n(n), g(n), lvl(n, -1), ptr(n) {}
    int addEdge(int u, int v, F c, F rc = 0) {          // rc > 0: undirected edge / Gomory-Hu
        assert(c >= 0 && rc >= 0 && c <= numeric_limits<F>::max() - rc);   // no overflow in e.c += d
        int i = es.size();
        g[u].push_back(i), es.push_back({v, c, c});
        g[v].push_back(i + 1), es.push_back({u, rc, rc});
        return i;
    }
    bool bfs(int s, int t, F w) {                       // w = smallest residual a phase may use
        lvl.assign(n, -1), ptr.assign(n, 0), lvl[s] = 0;
        vector<int> q{s};
        for (size_t i = 0; i < q.size(); i++)
            for (int id : g[q[i]]) {
                E &e = es[id];
                if (lvl[e.to] < 0 && e.c >= w) lvl[e.to] = lvl[q[i]] + 1, q.push_back(e.to);
            }
        return lvl[t] >= 0;
    }
    F dfs(int v, int t, F f) {
        if (v == t) return f;
        for (int &i = ptr[v]; i < (int)g[v].size(); i++) {
            int id = g[v][i]; E &e = es[id];
            if (lvl[e.to] != lvl[v] + 1 || e.c == 0) continue;
            if (F d = dfs(e.to, t, min(f, e.c))) { e.c -= d, es[id ^ 1].c += d; return d; }
        }
        return 0;
    }
    F calc(int s, int t, F lim = numeric_limits<F>::max(), bool scale = false) {
        assert(0 <= s && s < n && 0 <= t && t < n);     // an out-of-range s is a heap overflow
        if (s == t) return 0;                           // otherwise dfs(s) returns the limit
        F hi = 1, tot = 0;
        if (scale) for (auto &e : es) hi = max(hi, e.c);
        for (int L = scale ? 63 - __builtin_clzll(hi) : 0; L >= 0; L--)
            while (tot < lim && bfs(s, t, F(1) << L))        // tot < lim: bfs must never spin
                while (F d = dfs(s, t, lim - tot)) tot += d; // blocking flow of this phase
        return tot;
    }
    F flow(int id) { return es[id].oc - es[id].c; }     // optional
    bool inCut(int v) { return lvl[v] >= 0; }           // optional
    void reset() { lvl.assign(n, -1); for (auto &e : es) e.c = e.oc; }  // optional
};
