#pragma once
//min vertex cover for bipartite = !incut(L) ∪ incut(R)
//max antichain = nodes not in the vertex cover of the splitted graph

#include "macros.hpp"

struct dinic {
	using F = long long;
	struct E { int to; F c, oc; };
	int n; vector<E> es; vvi g; vi lvl, ptr;

	dinic(int n) : n(n), g(n), lvl(n, -1), ptr(n){}
	int addEdge(int u, int v, F c, F rc = 0){
		int i = es.size();
		g[u].pb(i), es.pb({v, c, c});
		g[v].pb(i + 1), es.pb({u, rc, rc});
		return i;
	}
	bool bfs(int s, int t, F w){
		lvl.assign(n, -1), ptr.assign(n, 0), lvl[s] = 0;
		vi q{s};
		rep(i, q.size())
			for(int id : g[q[i]]){
				E &e = es[id];
				if(lvl[e.to] < 0 && e.c >= w) lvl[e.to] = lvl[q[i]] + 1, q.pb(e.to);
			}
		return lvl[t] >= 0;
	}
	F dfs(int v, int t, F f){
		if(v == t) return f;
		for(int &i = ptr[v]; i < g[v].size(); i++){
			int id = g[v][i]; E &e = es[id];
			if(lvl[e.to] != lvl[v] + 1 || e.c == 0) continue;
			if(F d = dfs(e.to, t, min(f, e.c))){
				e.c -= d, es[id ^ 1].c += d;
				return d;
			}
		}
		return 0;
	}
	F calc(int s, int t, F lim = maxll, bool scale = false){
		if(s == t) return 0;
		F hi = 1, tot = 0;
		if(scale) for(auto &e : es) hi = max(hi, e.c);
		for(int L = scale ? 63 - __builtin_clzll(hi) : 0; L >= 0; L--)
			while(tot < lim && bfs(s, t, F(1) << L))
				while(F d = dfs(s, t, lim - tot)) tot += d;
		return tot;
	}
	F flow(int id){ // optional
		return es[id].oc - es[id].c;
	}
	bool inCut(int v){ // optional
		return lvl[v] >= 0;
	}
	void reset(){ // optional
		lvl.assign(n, -1);
		for(auto &e : es) e.c = e.oc;
	}
};
