#pragma once
// Eulerian trail / circuit — iterative Hierholzer, edge ids, directed or undirected.
// Give it a start vertex: for an open trail it must be an end (out-in = +1, or odd degree); for a
// circuit any vertex with an edge. A wrong start is not silently accepted — the walk is validated.
#include "macros.hpp"
#include <algorithm>

struct euler{
	int n; bool dir;
	vector<vpi> g;
	vi ptr, D;
	vc used;
	euler(int n, bool dir = false) : n(n), dir(dir), g(n), ptr(n), D(n){}
	int addEdge(int u, int v){
		int id = (int)used.size();
		used.pb(0), g[u].pb({v, id});
		if(!dir)
			g[v].pb({u, id});
		return id;
	}
	vi tour(int s){
		fill(all(D), 0), ptr.assign(n, 0), D[s] = 1;
		vi ans;
		vector<pi> st{{s, -1}};
		while(!st.empty()){
			int v = st.back().fi;
			while(ptr[v] < (int)g[v].size() && used[g[v][ptr[v]].se])
				ptr[v]++;
			if(ptr[v] == (int)g[v].size()){
				ans.pb(st.back().se), st.pop_back();
				continue;
			}
			auto [w, id] = g[v][ptr[v]++];
			used[id] = 1, st.pb({w, id}), D[v]--, D[w]++;
		}
		rep(v, n)
			if(D[v] < 0)
				return {};
		ans.pop_back();
		reverse(all(ans));
		return (int)ans.size() == (int)used.size() ? ans : vi{};
	}
	void reset(){ fill(all(used), 0); }
};
