// Complete example: max flow + minimum cut from one run.
// Input:
//   n m s t          vertices 0..n-1, m directed edges, source s, sink t
//   m lines: u v c   edge u->v with capacity c (write an undirected edge with rc = c instead)
// Output:
//   the max flow value, then the vertices on the source side of the min cut, then the cut edges.
//   With a `limit` argument the flow stops early (`calc(s, t, lim)`), but inCut() is only
//   meaningful after an unlimited calc: a stopped run ends on a SUCCESSFUL bfs, not a cut.
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_flow.cpp -o ex_flow
#include "flow.hpp"
#include <cstdio>

int main() {
    int n, m, s, t;
    if (scanf("%d %d %d %d", &n, &m, &s, &t) != 4) return 1;

    Dinic d(n);                                   // F = long long: never overflow a flow sum
    vector<int> id(m);
    for (int i = 0; i < m; i++) {
        int u, v; long long c;
        scanf("%d %d %lld", &u, &v, &c);
        id[i] = d.addEdge(u, v, c);               // id lets you read the flow back later
    }

    long long f = d.calc(s, t);
    printf("max flow = %lld\n", f);

    printf("source side:");
    for (int v = 0; v < n; v++) if (d.inCut(v)) printf(" %d", v);
    printf("\n");

    for (int i = 0; i < m; i++)                   // the edges worth cutting
        if (d.inCut(d.es[id[i] ^ 1].to) && !d.inCut(d.es[id[i]].to)) printf("cut %d->%d\n", d.es[id[i] ^ 1].to, d.es[id[i]].to);

    for (int i = 0; i < m; i++) printf("flow on edge %d = %lld\n", i, d.flow(id[i]));
    return 0;
}
