#include <bits/stdc++.h>
using namespace std;

struct dsu{
    vector<int> p, sz;
    dsu(int n) : p(n), sz(n, 1) { iota(p.begin(), p.end(), 0); }
    int find(int v){ return p[v] == v ? v : p[v] = find(p[v]); }
    void unite(int a, int b){
        a = find(a), b = find(b);
        if(a == b) return;
        if(sz[a] < sz[b]) swap(a, b);
        p[b] = a;
        sz[a] += sz[b];
    }
};