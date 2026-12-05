#pragma once
// Eulerian trail / circuit — iterative Hierholzer, edge ids, directed or undirected.
// Give it a start vertex: for an open trail it must be an end (out-in = +1, or odd degree); for a
// circuit any vertex with an edge. A wrong start is not silently accepted — the walk is validated.
#include "macros.hpp"
#include <algorithm>

struct Euler {
    int n; bool dir;
    vector<vpi> g;                     // g[v] = (to, edge id)
    vi ptr, D;                         // current arc ; walk balance
    vc used;                           // per edge id
    Euler(int n, bool dir = false) : n(n), dir(dir), g(n), ptr(n), D(n) {}
    int addEdge(int u, int v) {
        int id = sz(used);
        used.pb(0), g[u].pb({v, id});
        if (!dir) g[v].pb({u, id});
        return id;
    }
    vi tour(int s) {
        fill(all(D), 0), ptr.assign(n, 0), D[s] = 1;     // D: departs - arrivals, the walk must chain
        vi ans; vector<pi> st{{s, -1}};
        while (sz(st)) {
            int v = st.back().first;
            while (ptr[v] < sz(g[v]) && used[g[v][ptr[v]].second]) ptr[v]++;
            if (ptr[v] == sz(g[v])) { ans.pb(st.back().second), st.pop_back(); continue; }
            auto [w, id] = g[v][ptr[v]++];
            used[id] = 1, st.pb({w, id}), D[v]--, D[w]++;
        }
        rep(v, n) if (D[v] < 0) return {};               // departed more than arrived: it jumped
        ans.pop_back();                                  // the -1 sentinel
        reverse(all(ans));
        return sz(ans) == sz(used) ? ans : vi{};         // edges left over: not a single trail
    }
    void reset() { fill(all(used), 0); }
};
