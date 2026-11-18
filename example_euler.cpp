// Complete example: Eulerian circuit / trail, printed as a vertex sequence and as edge ids.
// Input:
//   n m dir      dir = 0 undirected, 1 directed; vertices 0..n-1
//   m lines: u v
// Output:
//   "no euler trail" if none exists, else one line with the route as VERTICES (m+1 of them) and one
//   line with the same tour as EDGE IDS. The ids are the unambiguous form: two parallel edges look
//   identical as vertices, and a loop is a vertex that repeats itself.
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_euler.cpp -o ex_euler
#include "euler.hpp"
#include <cstdio>

int main() {
    int n, m, dir;
    if (scanf("%d %d %d", &n, &m, &dir) != 3) return 1;

    Euler E(n, dir);
    for (int i = 0; i < m; i++) {
        int u, v;
        scanf("%d %d", &u, &v);
        E.addEdge(u, v);                     // the returned id is the edge index, 0..m-1 in order
    }

    vector<int> t = E.tour();                // edge ids; the start vertex is picked for you
    if (t.empty()) { printf("no euler trail\n"); return 0; }

    // Vertex sequence: where the trail starts, then the far endpoint of each edge in order.
    // For a directed graph the start is es[t[0]].from; undirected: an odd-degree vertex if the trail
    // is open (the walk reverses fine, so either end is acceptable), else either endpoint of edge 0.
    int cur = E.es[t[0]][dir ? 0 : 0];
    if (!dir) {
        vector<int> deg(n, 0);
        for (auto &e : E.es) deg[e[0]]++, deg[e[1]]++;
        for (int v = 0; v < n; v++) if (deg[v] % 2) { cur = v; break; }
    }
    printf("%d", cur);
    for (int id : t) {
        auto e = E.es[id];
        cur = (e[0] == cur) ? e[1] : e[0];   // step across the edge (a loop leaves cur unchanged)
        printf(" %d", cur);
    }
    printf("\n");
    for (int id : t) printf("%d ", id);
    printf("\n");
    return 0;
}
