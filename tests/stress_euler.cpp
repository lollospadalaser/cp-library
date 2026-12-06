// stress test for euler.hpp: tour() against an independent parity+connectivity oracle, and every
// returned trail verified to be a real walk over distinct edge ids (loops and parallel edges included).
// Build: clang++ -std=c++17 -O2 -I .. stress_euler.cpp -o /tmp/stress_euler && /tmp/stress_euler [scale]
#include "euler.hpp"
#include <cstdio>
#include <functional>
#include <random>

using ll = long long;
// a legal start computed from the edge list: an end vertex, else any vertex with an edge
static int pickStart(int n, const vector<array<int, 2>> &es, bool dir) {
    vector<int> bal(n, 0), has(n, 0);
    for (auto &e : es) { has[e[0]] = has[e[1]] = 1; if (dir) bal[e[0]]++, bal[e[1]]--; else bal[e[0]]++, bal[e[1]]++; }
    for (int v = 0; v < n; v++) if (dir ? bal[v] > 0 : (bal[v] & 1)) return v;
    for (int v = 0; v < n; v++) if (has[v]) return v;
    return -1;
}
#if EULER_AUTOSTART
#define TOUR(E, n, es, dir) (E).tour()
#else
#define TOUR(E, n, es, dir) (E).tour(pickStart(n, es, dir))
#endif
#ifndef EULER_AUTOSTART
#define EULER_AUTOSTART 0                  // 1 = legacy autostart build; euler.hpp v6 takes the start from the caller
#endif
#ifndef EULER_TOURS
#define EULER_TOURS 0                      // 1 = legacy tours() build; v6 dropped tours()
#endif

// existence: at most two trail ends, and every vertex with an edge in ONE component
static bool existsTextbook(int n, const vector<array<int, 2>> &es, bool dir) {
    vector<int> bal(n, 0), par(n), tou(n, 0);
    iota(par.begin(), par.end(), 0);
    function<int(int)> f = [&](int x) { return par[x] == x ? x : par[x] = f(par[x]); };
    for (auto &e : es) {
        int u = e[0], v = e[1];
        tou[u] = tou[v] = 1;
        par[f(u)] = f(v);
        if (dir) bal[u]++, bal[v]--; else bal[u]++, bal[v]++;
    }
    int ends = 0, root = -1;
    for (int v = 0; v < n; v++) {
        if (!tou[v]) continue;                                  // isolated vertices are ignored
        if (root < 0) root = f(v); else if (f(v) != root) return false;
        if (dir) { if (bal[v] < -1 || bal[v] > 1) return false; if (bal[v]) ends++; }
        else if (bal[v] & 1) ends++;
    }
    return ends <= 2;
}
// is `t` a walk over distinct ids, using each exactly once?
static bool isTrail(int n, const vector<array<int, 2>> &es, bool dir, const vector<int> &t, bool full = true) {
    int m = es.size();
    if (full && (int)t.size() != m) return false;
    vector<char> seen(m, 0);
    for (int id : t) { if (id < 0 || id >= m || seen[id]++) return false; }
    if (dir) {
        for (size_t i = 0; i + 1 < t.size(); i++) if (es[t[i]][1] != es[t[i + 1]][0]) return false;
        return true;
    }
    for (int flip = 0; flip < 2; flip++) {                       // undirected: either direction of edge 0
        int cur = es[t[0]][flip];
        bool ok = true;
        for (size_t i = 0; i < t.size() && ok; i++) {
            auto e = es[t[i]];
            int v = (e[0] == cur) ? e[1] : (e[1] == cur) ? e[0] : -1;
            if (v < 0) ok = false; else cur = v;
        }
        if (ok) return true;
    }
    return false;
}

int main(int argc, char **argv) {
    int scale = argc > 1 ? atoi(argv[1]) : 1;
    mt19937 rng(987654321);
    ll cases = 0, checks = 0, bad = 0, withTrail = 0, multiComp = 0;

    for (int it = 0; it < 200000 * scale; it++) {
        int n = 1 + rng() % 7, m = rng() % 10;
        bool dir = rng() % 2;
        Euler E(n, dir);
        vector<array<int, 2>> es;
        for (int k = 0; k < m; k++) {
            int u = rng() % n, v = rng() % n;
            E.addEdge(u, v);
            es.push_back({u, v});
        }
        vector<int> t = m ? TOUR(E, n, es, dir) : vector<int>();
        cases++;
        bool want = m > 0 && existsTextbook(n, es, dir);
        bool got = !t.empty();
        if (got != want) {
            if (++bad < 6) {
                printf("EXISTS MISMATCH dir=%d want=%d got=%d edges:", (int)dir, (int)want, (int)got);
                for (auto &e : es) printf(" %d-%s%d", e[0], dir ? ">" : "-", e[1]);
                printf("\n");
            }
            continue;
        }
        if (!got) continue;
        withTrail++;
        checks++;
        if (!isTrail(n, es, dir, t)) { if (++bad < 6) printf("NOT A TRAIL dir=%d\n", (int)dir); continue; }
#if EULER_TOURS
        // tours(): every component balanced -> the union must be every edge, each part a circuit
        Euler F(n, dir);
        for (auto &e : es) F.addEdge(e[0], e[1]);
        bool balanced = true;
        for (int v = 0; v < n; v++) balanced &= (F.bal[v] == 0);
        auto parts = F.tours();
        if (balanced && !parts.empty()) {
            vector<int> all; for (auto &p : parts) all.insert(all.end(), p.begin(), p.end());
            checks++;
            if (all.size() != es.size() || !isTrail(n, es, dir, all)) { if (++bad < 6) printf("TOURS not a cover\n"); }
            if (parts.size() > 1) multiComp++;
            for (auto &p : parts) { checks++; if (!isTrail(n, es, dir, p, false)) { if (++bad < 6) printf("TOURS part invalid\n"); break; } }
        }
#endif
    }
    // ---------- multi-component circuits: unions of cycles, so every degree is even by construction
    for (int it = 0; it < 20000 * scale; it++) {
        int n = 3 + rng() % 9, comps = 1 + rng() % 3, m = 0;
        bool dir = rng() % 2;
        Euler E(n, dir);
        vector<array<int, 2>> es;
        vector<vector<int>> groups(comps);                       // vertex pool per component
        for (int v = 0; v < n; v++) groups[v % comps].push_back(v);
        for (int c = 0; c < comps; c++) {
            if (groups[c].size() < (dir ? 2 : 2)) continue;
            int cyc = 1 + rng() % 3;
            for (int q = 0; q < cyc; q++) {
                int len = 2 + rng() % 3;
                int prev = groups[c][rng() % groups[c].size()], first = prev;
                for (int k = 0; k < len; k++) {
                    int nxt = groups[c][rng() % groups[c].size()];
                    if (nxt == prev) continue;                    // keep it a cycle, not a loop
                    E.addEdge(prev, nxt); es.push_back({prev, nxt}); m++;
                    if (!dir) { E.addEdge(nxt, prev); es.push_back({nxt, prev}); m++; }  // both directions: even degrees
                    prev = nxt;
                }
                if (prev != first) { E.addEdge(prev, first); es.push_back({prev, first}); m++;
                    if (!dir) { E.addEdge(first, prev); es.push_back({first, prev}); m++; } }
            }
        }
        if (!m) continue;
        cases++;
#if EULER_TOURS
        auto parts = E.tours();
        vector<int> all; for (auto &p : parts) all.insert(all.end(), p.begin(), p.end());
        vector<char> seen(m, 0);
        bool perm = (int)all.size() == m;
        for (int id : all) if (id < 0 || id >= m || seen[id]++) perm = false;    // a cover, NOT one walk
        checks += 2;
        if (!perm) { if (++bad < 6) printf("MULTICOMP cover bad (%zu vs %d)\n", all.size(), m); }
        for (auto &p : parts) { checks++; if (!isTrail(n, es, dir, p, false)) { if (++bad < 6) printf("MULTICOMP part invalid\n"); break; } }
        if (parts.size() > 1) multiComp++;
        if (!TOUR(E, n, es, dir).empty()) { if (++bad < 6) printf("MULTICOMP tour() should be empty\n"); }
#endif
    }

    // ---------- contract edges: explicit s, reset(), tours() on a non-Eulerian graph
    {
        vector<array<int, 2>> tri = {{0, 1}, {1, 2}, {2, 0}};
        Euler C(3, false); for (auto &e : tri) C.addEdge(e[0], e[1]);
        for (int s : {0, 1, 2}) {                                    // circuit: every vertex may start
            C.reset();
            auto t = C.tour(s); checks++;
            if (t.empty() || !isTrail(3, tri, false, t)) { if (++bad < 6) printf("circuit start %d rejected\n", s); }
        }
        vector<array<int, 2>> path = {{0, 1}, {1, 2}};
        Euler P(3, false); for (auto &e : path) P.addEdge(e[0], e[1]);
        checks++;
        if (!P.tour(1).empty()) { if (++bad < 6) printf("mid-vertex start accepted on an open trail\n"); }
        for (int s : {0, 2}) {                                       // both ends are legal
            P.reset(); auto t = P.tour(s); checks++;
            if (t.empty() || !isTrail(3, path, false, t)) { if (++bad < 6) printf("end start %d rejected\n", s); }
        }
        vector<array<int, 2>> dpath = {{0, 1}, {1, 2}};
        Euler D(3, true); for (auto &e : dpath) D.addEdge(e[0], e[1]);
        for (int s : {0, 1, 2}) {                                    // directed: only vertex 0 may start
            D.reset(); auto t = D.tour(s); checks++;
            bool ok = (s == 0) ? (!t.empty() && isTrail(3, dpath, true, t)) : t.empty();
            if (!ok) { if (++bad < 6) printf("directed explicit start %d wrong\n", s); }
        }
#if EULER_TOURS
        Euler S(4, false);                                           // star: 4 odd -> tours() must refuse
        for (auto e : {array<int, 2>{0, 1}, array<int, 2>{0, 2}, array<int, 2>{0, 3}}) S.addEdge(e[0], e[1]);
        checks++;
        auto parts = S.tours();
        if (!parts.empty()) { if (++bad < 6) printf("tours() accepted a non-Eulerian graph\n"); }
#endif
        {
            vector<array<int, 2>> pr = {{0, 1}, {1, 2}};             // reset: the same object answers again
            Euler R(3, false); for (auto &e : pr) R.addEdge(e[0], e[1]);
            auto t1 = R.tour(0); R.reset(); auto t2 = R.tour(0); checks++;
            if (t1.empty() || t2.empty() || t1 != t2) { if (++bad < 6) printf("reset did not rebuild the graph\n"); }
        }
    }

    printf("%lld graphs (%lld with a trail, %lld multi-component), %lld checks, %lld failures\n",
           cases, withTrail, multiComp, checks, bad);
    return bad != 0;
}
