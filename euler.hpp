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
		int id = sz(used);
		used.pb(0), g[u].pb({v, id});
		if(!dir)
			g[v].pb({u, id});
		return id;
	}
	vi tour(int s){
		fill(D.begin(), D.end(), 0), ptr.assign(n, 0), D[s] = 1;
		vi ans;
		vector<pi> st{{s, -1}};
		while(sz(st)){
			int v = st.back().first;
			while(ptr[v] < sz(g[v]) && used[g[v][ptr[v]].second])
				ptr[v]++;
			if(ptr[v] == sz(g[v])){
				ans.pb(st.back().second), st.pop_back();
				continue;
			}
			auto [w, id] = g[v][ptr[v]++];
			used[id] = 1, st.pb({w, id}), D[v]--, D[w]++;
		}
		rep(v, n)
			if(D[v] < 0)
				return {};
		ans.pop_back();
		reverse(ans.begin(), ans.end());
		return sz(ans) == sz(used) ? ans : vi{};
	}
	void reset(){
		fill(used.begin(), used.end(), 0);
	}
};
