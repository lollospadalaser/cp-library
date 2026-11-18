#pragma once
// Eulerian trail / circuit — iterative Hierholzer, one edge id per edge (undirected edges are pushed
// into BOTH endpoints with the SAME id, so a single used[] flag kills the whole edge).
//   Euler(n, dir = false)      dir: false = undirected, true = directed
//   int addEdge(u, v)          returns the edge id; a loop adds 2 to the degree (undirected) or 1 in
//                              and 1 out (directed)
//   vector<int> tour(s = -1)   the trail as EDGE IDS in order; {} if no trail covers every edge.
//                              s = -1 picks an end vertex (odd degree / balance +1) or any with an edge.
//                              Vertices are recovered from es[id] = {from, to} and the walk direction.
//   vector<vector<int>> tours()  one circuit per edge component — assumes every component is
//                              Eulerian (all degrees even / in == out); use tour() for the check.
// Checks tour() does: degree/balance (at most two ends, |out-in| <= 1), and the walk must consume all
// m edges — leftover edges mean a second component, so no single trail exists.
// Iterative on purpose: the recursion measures ~80 B/frame and dies silently near 1e5 frames on an
// 8 MB stack (V and E can both be 1e6 here). O(V + E) per tour.
#include <algorithm>
#include <array>
#include <cassert>
#include <vector>
using namespace std;

struct Euler {
    int n; bool dir;
    vector<array<int, 2>> es;                   // per edge: {from, to}
    vector<vector<pair<int, int>>> g;            // g[v]: (to, edge id)
    vector<int> bal;                             // directed: out - in; undirected: degree
    vector<char> used;                           // per EDGE, not per arc

    Euler(int n, bool dir = false) : n(n), dir(dir), g(n), bal(n) {}
    int addEdge(int u, int v) {
        int id = es.size();
        assert(0 <= u && u < n && 0 <= v && v < n);
        es.push_back({u, v}), used.push_back(0);
        g[u].push_back({v, id});
        if (!dir) g[v].push_back({u, id});
        bal[u]++, bal[v] += dir ? -1 : 1;
        return id;
    }
    vector<int> walk(int s) {                    // Hierholzer: consume edges, collect on pop, reverse once
        vector<int> ptr(n), ans;
        vector<pair<int, int>> st{{s, -1}};
        while (!st.empty()) {
            int v = st.back().first;
            while (ptr[v] < (int)g[v].size() && used[g[v][ptr[v]].second]) ptr[v]++;
            if (ptr[v] == (int)g[v].size()) ans.push_back(st.back().second), st.pop_back();
            else { auto [to, id] = g[v][ptr[v]++]; used[id] = 1, st.push_back({to, id}); }
        }
        ans.pop_back();                          // the -1 sentinel
        reverse(ans.begin(), ans.end());
        return ans;
    }
    vector<int> tour(int s = -1) {
        int m = es.size(), ends = 0;
        for (int v = 0; v < n; v++) {
            int d = bal[v];
            if (dir && (d < -1 || d > 1)) return {};                    // |out - in| > 1: impossible
            if (!d) continue;
            if (dir ? d > 0 : (d & 1)) {                                // a start candidate
                if (++ends > 2) return {};
                if (s < 0) s = v;                                       // directed: only +1 may start
            } else if (dir && ++ends > 2) return {};                      // the -1 end: counts, never starts
        }
        if (s < 0) for (int v = 0; v < n && s < 0; v++) if (!g[v].empty()) s = v;
        auto t = s < 0 ? vector<int>{} : walk(s);                        // s < 0: no edges at all
        return (int)t.size() == m ? t : vector<int>{};                   // edges left: another component
    }
    vector<vector<int>> tours() {                // optional: one circuit per component
        vector<vector<int>> res;
        for (int v = 0; v < n; v++)
            for (auto &e : g[v]) if (!used[e.second]) { res.push_back(walk(v)); break; }
        return res;
    }
};
