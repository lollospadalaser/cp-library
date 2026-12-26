#pragma once
// lca by Euler tour + sparse table (min of entry times): O(n log n) build, O(1) query, root r.
#include "spar.hpp"

struct lca{
	vi tim, path;
	spar<int> rmq;
	vi gen(const vvi &g, int r){
		int n = g.size(), t = 0;
		tim.resize(n);
		vi par(n, -1), st{r}, ret;
		par[r] = r;
		while(st.size()){
			int v = st.back();
			st.pop_back();
			tim[v] = t++;
			if(v != r) path.pb(par[v]), ret.pb(tim[par[v]]);
			for(int y : g[v]) if(y != par[v])
				par[y] = v, st.pb(y);
		}
		return ret;
	}
	lca(const vvi &g, int r = 0) : rmq(gen(g, r)){}
	int get(int a, int b) const{
		if(a == b) return a;
		int l = tim[a], r = tim[b];
		if(l > r) swap(l, r);
		return path[rmq.prod(l, r)];
	}
};
