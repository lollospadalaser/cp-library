#pragma once
// Shared contest prelude: the macros/typedefs Lollo's template already defines, so library headers can
// use them without re-declaring them. Everything is #ifndef-guarded.
// This is the only standard include a header needs: <bits/stdc++.h> covers the whole library, so the
// other headers import nothing but this file and their siblings.
// Deliberately NOT here: `f`/`s` — they shadow every local and loop variable (that is exactly why
// benq's EulerPath cannot be built with his own prelude), and `sz` — the template does not define it,
// so headers write v.size() / v.n() instead.
// `all`/`allr` ARE here, so a member named all() can never be called again in a file that includes
// this: bits.hpp names its predicate full() for that reason, not all(). <bits/stdc++.h> has already
// pulled <bitset> in before the macro exists, so the include order does not matter.
#include <bits/stdc++.h>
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
#ifndef all
#define all(a) (a).begin(), (a).end()
#endif
#ifndef allr
#define allr(a) (a).rbegin(), (a).rend()
#endif
#ifndef pb
#define pb push_back
#endif
#ifndef fi
#define fi first
#endif
#ifndef se
#define se second
#endif
#ifndef nl
#define nl '\n'
#endif
#ifndef maxint
#define maxint numeric_limits<int>::max()
#endif
#ifndef minint
#define minint numeric_limits<int>::min()
#endif
#ifndef maxll
#define maxll numeric_limits<ll>::max()
#endif
#ifndef minll
#define minll numeric_limits<ll>::min()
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
