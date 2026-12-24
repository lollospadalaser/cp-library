#pragma once
#include "macros.hpp"

struct dsu{
	vector<int> p, s;
	dsu(int n) : p(n), s(n, 1){ iota(all(p), 0); }
	int find(int v){ return p[v] == v ? v : p[v] = find(p[v]); }
	void merge(int a, int b){
		a = find(a), b = find(b);
		if(a == b) return;
		if(s[a] < s[b]) swap(a, b);
		p[b] = a;
		s[a] += s[b];
	}
};
