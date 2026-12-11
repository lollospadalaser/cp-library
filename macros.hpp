#pragma once
// Shared contest prelude: the macros/typedefs Lollo's template already defines, so library headers can
// use them without re-declaring them. Everything is #ifndef-guarded.
// all/allr are NOT here either: a function-like macro named `all` breaks any `.all()` member
// (bits.hpp has one) and std::bitset's. Deliberately NOT here: `#define f first` / `#define s second` — any function with a parameter named
// s or f stops compiling (that is exactly why benq's euler header cannot be built with his own prelude).
#include <string>
#include <utility>
#include <vector>
using namespace std;

#ifndef rep
#define rep(i, x) for (int i = 0; i < (x); i++)
#endif
#ifndef reps
#define reps(i, j, x) for (int i = (j); i < (x); i++)
#endif
#ifndef repp
#define repp(i, x) for (int i = 1; i <= (x); i++)
#endif
#ifndef pb
#define pb push_back
#endif
#ifndef sz
#define sz(x) (int)(x).size()
#endif
#ifndef nl
#define nl '\n'
#endif

using ll = long long;
using vi = vector<int>;
using vvi = vector<vi>;
using pi = pair<int, int>;
using vpi = vector<pi>;
using vb = vector<bool>;
using vc = vector<char>;
using vs = vector<string>;
// The two unsigned aliases the template already declares. Library headers use these names
// (never u32/u64), and a redundant alias to the same type is legal, so a solution that opens
// with its own typedefs compiles whether or not it includes this file first.
using ull = unsigned long long;
using ui = unsigned int;
