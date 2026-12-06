// stress test for flow.hpp: brute force min-cut on tiny graphs, Edmonds-Karp on medium ones,
// plus every documented feature (flow(id), inCut, lim, reset, scaling).
// Build: clang++ -std=c++17 -O2 -I .. stress_flow.cpp -o /tmp/stress_flow && /tmp/stress_flow [scale]
#include "flow.hpp"
#include <array>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <random>

using ll = long long;

// ---------- oracle 1: brute force over every s-t cut (independent of any flow algorithm)
static ll bruteMinCut(int n, const vector<array<ll, 3>> &arcs, int s, int t) {
    ll best = LLONG_MAX;
    for (int mask = 0; mask < (1 << n); mask++) {
        if (!(mask >> s & 1) || (mask >> t & 1)) continue;
        ll cut = 0;
        for (auto &a : arcs) if ((mask >> a[0] & 1) && !(mask >> a[1] & 1)) cut += a[2];
        best = min(best, cut);
    }
    return best;
}

// ---------- oracle 2: Edmonds-Karp (BFS augmenting paths, different algorithm from dinic)
struct EK {
    struct E { int to; ll c; };
    vector<E> es; vector<vector<int>> g;
    EK(int n) : g(n) {}
    void add(int u, int v, ll c, ll rc = 0) {
        int i = es.size();
        g[u].push_back(i), es.push_back({v, c});
        g[v].push_back(i + 1), es.push_back({u, rc});
    }
    ll calc(int s, int t) {
        ll tot = 0;
        for (;;) {
            vector<int> par(es.size() / 2 + 1, -1), pv(g.size(), -2), q{s};
            pv[s] = -1;
            for (size_t i = 0; i < q.size() && pv[t] == -2; i++)
                for (int id : g[q[i]]) {
                    if (es[id].c > 0 && pv[es[id].to] == -2) pv[es[id].to] = id, q.push_back(es[id].to);
                }
            if (pv[t] == -2) return tot;
            ll d = LLONG_MAX;
            for (int v = t; v != s; v = es[pv[v] ^ 1].to) d = min(d, es[pv[v]].c);
            for (int v = t; v != s; v = es[pv[v] ^ 1].to) es[pv[v]].c -= d, es[pv[v] ^ 1].c += d;
            tot += d;
        }
    }
};

static mt19937_64 rng(20261117);

int main(int argc, char **argv) {
    int scale = argc > 1 ? atoi(argv[1]) : 1;
    long long cases = 0, checks = 0, bad = 0;

    // ---------- tiny graphs: max flow == min cut, over every subset
    for (int it = 0; it < 60000 * scale; it++) {
        if (it % 5000 == 0) { printf("  tiny %d cases, bad=%lld\n", it, (long long)bad); fflush(stdout); }
        int n = 2 + rng() % 5, m = rng() % 13;
        int s = rng() % n, t = rng() % n;
        if (s == t) t = (t + 1) % n;
        vector<array<ll, 3>> arcs;                       // exactly the arcs that enter the graph
        vector<pair<ll, ll>> caps;                       // (cap, rcap) per added edge, in id/2 order
        dinic d(n);
        for (int k = 0; k < m; k++) {
            int u = rng() % n, v = rng() % n;
            ll c = rng() % 5, rc = (rng() % 4 == 0) ? (ll)(rng() % 5) : 0;
            d.addEdge(u, v, c, rc); caps.push_back({c, rc});
            arcs.push_back({u, v, c});
            if (rc) arcs.push_back({v, u, rc});
        }
        ll got = d.calc(s, t);
        ll want = bruteMinCut(n, arcs, s, t);
        cases++;
        if (got != want) {
            if (++bad < 6) {
                printf("MINCUT MISMATCH n=%d s=%d t=%d got=%lld want=%lld\narcs:", n, s, t, got, want);
                for (auto &a : arcs) printf(" (%d->%d,%lld)", (int)a[0], (int)a[1], a[2]);
                printf("\n");
            }
            continue;
        }
        // scaling must agree on the same graph
        d.reset();
        ll sc = d.calc(s, t, LLONG_MAX, true);
        if (sc != want && ++bad < 6) printf("SCALING MISMATCH got=%lld want=%lld\n", sc, want);
        // lim contract, and flow(id)/inCut after an UNlimited calc
        d.reset();
        ll full = d.calc(s, t);
        for (ll lim = 0; lim <= full + 2; lim++) {
            d.reset();
            ll f = d.calc(s, t, lim);
            checks++;
            if (f != min(lim, full) && ++bad < 6) printf("LIM MISMATCH lim=%lld got=%lld want=%lld\n", lim, f, min(lim, full));
        }
        // conservation + capacity bounds through flow(id)
        vector<ll> in(n, 0), out(n, 0);
        for (size_t id = 0; id < d.es.size(); id += 2) {
            ll f = d.flow(id);
            checks++;
            ll c = caps[id / 2].first, rc = caps[id / 2].second;   // net flow: [-rc, c]
            if (f < -rc || f > c) { if (++bad < 6) printf("FLOW BOUND bad f=%lld cap=%lld rcap=%lld\n", f, c, rc); }
            out[d.es[id ^ 1].to] += f;                   // reverse arc's to == forward's from
            in[d.es[id].to] += f;
        }
        for (int v = 0; v < n; v++) {
            checks++;
            ll bal = out[v] - in[v];
            if (v != s && v != t && bal != 0 && ++bad < 6) printf("CONSERVATION v=%d bal=%lld\n", v, bal);
        }
        if (out[s] - in[s] != full && ++bad < 6) printf("SOURCE FLOW %lld vs %lld\n", out[s] - in[s], full);
        // inCut: the cut it reports must be worth exactly `full`
        ll cut = 0; int cnt = 0;
        for (int v = 0; v < n; v++) cnt += d.inCut(v);
        for (auto &a : arcs) cut += (d.inCut(a[0]) && !d.inCut(a[1])) ? a[2] : 0;
        checks++;
        if (cnt == 0 || cnt == n || cut != full) {
            if (++bad < 6) printf("MINCUT SET wrong: cut=%lld flow=%lld cnt=%d\n", cut, full, cnt);
        }
        // reset is exact: a second run reproduces the first
        d.reset();
        checks++;
        if (d.calc(s, t) != full && ++bad < 6) printf("RESET not exact\n");
    }

    // ---------- medium graphs vs Edmonds-Karp
    for (int it = 0; it < 300 * scale; it++) {
        if (it % 50 == 0) { printf("  medium %d cases, bad=%lld\n", it, (long long)bad); fflush(stdout); }
        int n = 2 + rng() % 59, m = rng() % 200 + 1, s = 0, t = n - 1;
        int shape = it % 4;
        dinic d(n); EK ek(n);
        auto put = [&](int u, int v, ll c) { d.addEdge(u, v, c); ek.add(u, v, c); };
        for (int k = 0; k < m; k++) {
            int u, v;
            if (shape == 1) { u = rng() % n; v = rng() % n; if (u > v) swap(u, v); }       // DAG
            else if (shape == 2) { u = rng() % (n / 2); v = n / 2 + rng() % (n - n / 2); }  // bipartite
            else { u = rng() % n; v = rng() % n; }
            put(u, v, 1 + (ll)(rng() % 1000000));
        }
        ll want = ek.calc(s, t), got = d.calc(s, t);
        cases++;
        if (got != want) { if (++bad < 6) printf("EK MISMATCH n=%d got=%lld want=%lld\n", n, got, want); continue; }
        d.reset();
        checks++;
        if (d.calc(s, t, LLONG_MAX, true) != want && ++bad < 6) printf("EK/SCALE MISMATCH\n");
    }

    // ---------- contract edges the fuzz loops cannot reach
    { dinic d(3);                                   // inCut before any calc: all false, no crash
      d.addEdge(0, 1, 4);
      checks += 3;
      if (d.inCut(0) || d.inCut(1) || d.inCut(2)) { if (++bad < 6) printf("INCUT BEFORE CALC not false\n"); } }
    for (int lim : {0, 5, -1}) {                    // s == t is 0, never the limit
        dinic d(4); d.addEdge(0, 1, 7);
        checks++;
        ll got = lim < 0 ? d.calc(2, 2) : d.calc(2, 2, lim);
        if (got != 0 && ++bad < 6) printf("s==t returned %lld (lim=%d)\n", got, lim);
    }

    // ---------- speed guard: the one bug class a value test cannot see. If a phase pushed a single
    // augmenting path instead of the whole blocking flow, this matching goes from ~0.2 s to minutes.
    {
        int L = 20000, R = 20000, M = 40000;
        dinic d(L + R + 2); int s = L + R, t = s + 1;
        for (int i = 0; i < L; i++) d.addEdge(s, i, 1);
        for (int j = 0; j < R; j++) d.addEdge(L + j, t, 1);
        for (int k = 0; k < M; k++) d.addEdge(ll(rng() % L), ll(L) + ll(rng() % R), 1);
        auto t0 = chrono::steady_clock::now();
        ll m = d.calc(s, t);
        double ms = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();
        printf("speed guard: bipartite matching 2e4+2e4/4e4 = %lld in %.0f ms (budget 500)\n", m, ms);
        if (ms > 500) { printf("SPEED GUARD FAILED: a phase must push a blocking flow, not one path\n"); bad++; }
    }

    printf("%lld graphs, %lld checks, %lld failures\n", cases, checks, bad);
    return bad != 0;
}
