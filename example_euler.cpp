// Complete example: Eulerian circuit / trail, printed as vertices and as edge ids.
// Input:
//   n m dir      dir = 0 undirected, 1 directed; vertices 0..n-1
//   m lines: u v
// Output:
//   "no euler trail" if none exists, else the route as VERTICES (m+1 of them) and as EDGE IDS.
// The header returns ids, so keep your own copy of the endpoints (ids are 0..m-1 in input order) —
// and pick the start yourself: an end vertex for an open trail, anything with an edge for a circuit.
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_euler.cpp -o ex_euler
#include "euler.hpp"
#include <cstdio>

int main() {
    int n, m, dir;
    if (scanf("%d %d %d", &n, &m, &dir) != 3) return 1;

    Euler E(n, dir);
    vpi es;
    vi bal(n);                               // out - in (directed) / degree (undirected)
    rep(i, m) {
        int u, v;
        scanf("%d %d", &u, &v);
        E.addEdge(u, v), es.pb({u, v});
        bal[u]++, bal[v] += dir ? -1 : 1;
    }

    int s = -1;                              // an end of an open trail, else any vertex with an edge
    rep(v, n) if (dir ? bal[v] > 0 : (bal[v] & 1)) { s = v; break; }
    if (s < 0) rep(v, n) if (bal[v]) { s = v; break; }
    if (s < 0) { printf("no euler trail\n"); return 0; }

    vi t = E.tour(s);                        // edge ids; {} if this start or this graph is no good
    if (t.empty()) { printf("no euler trail\n"); return 0; }

    printf("%d", s);
    int cur = s;
    for (int id : t) {
        auto [a, b] = es[id];
        cur = (a == cur) ? b : a;            // step across the edge (a loop leaves cur unchanged)
        printf(" %d", cur);
    }
    printf("\n");
    for (int id : t) printf("%d ", id);
    printf("\n");
    return 0;
}
