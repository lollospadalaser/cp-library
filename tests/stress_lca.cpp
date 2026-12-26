// Stress test for lca.hpp — Euler-tour + sparse-table LCA against brute force on random trees
// with random relabeling and root, 1-indexed graphs, edge shapes and an n = 200000 path.
// Build:  clang++ -std=c++17 -O2 -I .. stress_lca.cpp -o stress_lca
// Run:    ./stress_lca [scale]
#include "lca.hpp"

#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <vector>

static std::mt19937_64 RNG(20261226);
static long long CHECKS = 0;

[[noreturn]] static void fail(const char *what, int a = -1, int b = -1){
    std::printf("  FAIL [%s] a=%d b=%d\n", what, a, b);
    std::exit(1);
}
static void check(bool ok, const char *what, int a = -1, int b = -1){
    CHECKS++;
    if (!ok) fail(what, a, b);
}

struct brute{
    std::vector<int> par, dep;
    brute(const std::vector<std::vector<int>> &g, int r) : par(g.size(), -1), dep(g.size()){
        std::vector<int> st{r};
        par[r] = r;
        while (!st.empty()){
            int v = st.back();
            st.pop_back();
            for (int y : g[v]) if (y != par[v]) par[y] = v, dep[y] = dep[v] + 1, st.push_back(y);
        }
    }
    int get(int a, int b) const{
        while (dep[a] > dep[b]) a = par[a];
        while (dep[b] > dep[a]) b = par[b];
        while (a != b) a = par[a], b = par[b];
        return a;
    }
};

static void check_tree(const std::vector<std::vector<int>> &g, int root, int queries){
    lca L(g, root);
    brute B(g, root);
    int n = (int)g.size();
    for (int q = 0; q < queries; q++){
        int a = int(RNG() % n), b = int(RNG() % n);
        check(L.get(a, b) == B.get(a, b), "lca != brute", a, b);
    }
    // every vertex matches itself
    for (int v = 0; v < n; v++)
        check(L.get(v, v) == v, "self lca", v, v);
}

int main(int argc, char **argv){
    const int scale = argc > 1 ? std::atoi(argv[1]) : 1;

    // random trees, random relabeling, random root
    for (int t = 0; t < 3000 * scale; t++){
        int n = 1 + int(RNG() % 60);
        std::vector<std::pair<int, int>> edges;
        for (int v = 1; v < n; v++) edges.push_back({int(RNG() % v), v});
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), RNG);
        std::vector<std::vector<int>> g(n);
        for (auto &e : edges){
            int a = perm[e.first], b = perm[e.second];
            g[a].push_back(b), g[b].push_back(a);
        }
        int root = int(RNG() % n);
        check_tree(g, root, n <= 12 ? n * n : 60);
    }
    std::printf("  random trees (relabeled, random root) vs brute force: OK\n");

    // 1-indexed graph with root 1 (vertex 0 unused)
    for (int t = 0; t < 500 * scale; t++){
        int n = 1 + int(RNG() % 40);
        std::vector<std::vector<int>> g(n + 1);
        for (int v = 2; v <= n; v++){
            int p = 1 + int(RNG() % (v - 1));
            g[v].push_back(p), g[p].push_back(v);
        }
        int root = 1 + int(RNG() % n);
        lca L(g, root);
        brute B(g, root);
        for (int q = 0; q < 60; q++){
            int a = 1 + int(RNG() % n), b = 1 + int(RNG() % n);
            check(L.get(a, b) == B.get(a, b), "1-indexed lca != brute", a, b);
        }
    }
    std::printf("  1-indexed graphs: OK\n");

    // shapes: n = 1, star, path of 200000 (iterative build must not hit the stack)
    {
        std::vector<std::vector<int>> one(1);
        check_tree(one, 0, 1);
        int n = 1000;
        std::vector<std::vector<int>> star(n);
        for (int v = 1; v < n; v++) star[0].push_back(v), star[v].push_back(0);
        check_tree(star, 0, 200);
        check_tree(star, 7, 200);
        int m = 200000;
        std::vector<std::vector<int>> path(m);
        for (int i = 0; i + 1 < m; i++) path[i].push_back(i + 1), path[i + 1].push_back(i);
        lca P(path, 0);
        check(P.get(0, m - 1) == 0, "path endpoints", 0, m - 1);
        check(P.get(m - 2, m - 1) == m - 2, "path last edge", m - 2, m - 1);
        check(P.get(12345, 199999) == 12345, "path inner", 12345, 199999);
    }
    std::printf("  n=1, star, path 200000: OK\n");
    std::printf("OK %lld checks\n", CHECKS);
    return 0;
}
