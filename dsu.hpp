#pragma once
// dsu.hpp — disjoint set union, union by size + path compression.  dsu d(n); d.find(v); d.merge(a, b);
#include "macros.hpp"
#include <numeric>

struct dsu{
	vector<int> p, s;                    // s = component size; named s, not sz: macros.hpp defines sz()
	dsu(int n) : p(n), s(n, 1){
		iota(p.begin(), p.end(), 0);
	}
	int find(int v){
		return p[v] == v ? v : p[v] = find(p[v]);
	}
	void merge(int a, int b){
		a = find(a), b = find(b);
		if(a == b) return;
		if(s[a] < s[b]) swap(a, b);
		p[b] = a;
		s[a] += s[b];
	}
};
