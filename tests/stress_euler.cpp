// stress test for euler.hpp: tour() against an independent parity+connectivity oracle, and every
// returned trail verified to be a real walk over distinct edge ids (loops and parallel edges included).
// Build: clang++ -std=c++17 -O2 -I .. stress_euler.cpp -o /tmp/stress_euler && /tmp/stress_euler [scale]
#include "euler.hpp"
#include <cstdio>
#include <functional>
#include <random>

using ll = long long;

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
        vector<int> t = E.tour();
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
        auto parts = E.tours();
        vector<int> all; for (auto &p : parts) all.insert(all.end(), p.begin(), p.end());
        vector<char> seen(m, 0);
        bool perm = (int)all.size() == m;
        for (int id : all) if (id < 0 || id >= m || seen[id]++) perm = false;    // a cover, NOT one walk
        checks += 2;
        if (!perm) { if (++bad < 6) printf("MULTICOMP cover bad (%zu vs %d)\n", all.size(), m); }
        for (auto &p : parts) { checks++; if (!isTrail(n, es, dir, p, false)) { if (++bad < 6) printf("MULTICOMP part invalid\n"); break; } }
        if (parts.size() > 1) multiComp++;
        if (!E.tour().empty()) { if (++bad < 6) printf("MULTICOMP tour() should be empty\n"); }
    }

    printf("%lld graphs (%lld with a trail, %lld multi-component), %lld checks, %lld failures\n",
           cases, withTrail, multiComp, checks, bad);
    return bad != 0;
}
