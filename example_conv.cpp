// Complete example: conv.hpp on the standard "multiply two polynomials" input.
//
// Input:
//   n m
//   a_0 ... a_{n-1}
//   b_0 ... b_{m-1}
// Output:
//   c_0 ... c_{n+m-2}   where c_k = sum a_j * b_{k-j} mod 998244353
//   and the line "naive ok" when the same result is recomputed in O(nm) (small inputs only).
//
// This is AtCoder practice2-F / most "polynomial multiplication" tasks, unchanged.
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_conv.cpp -o ex_conv
#include "conv3.hpp"
#include <cstdio>
#include <vector>
using namespace std;

int main() {
    int n, m;
    if (scanf("%d %d", &n, &m) != 2) return 1;
    vector<int> a(n), b(m);
    for (int &x : a) scanf("%d", &x);
    for (int &x : b) scanf("%d", &x);

    vector<int> c = conv_arb(a, b, 998244353);              // 11 us at n = m = 1000, 49 ms at n = m = 10^6
    for (size_t i = 0; i < c.size(); i++) printf("%d%c", c[i], i + 1 == c.size() ? '\n' : ' ');

    if (n <= 400 && m <= 400) {                         // self-check on small inputs
        vector<long long> ref(n + m - 1, 0);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++) ref[i + j] = (ref[i + j] + (long long)a[i] * b[j]) % 998244353;
        for (int i = 0; i < n + m - 1; i++)
            if (ref[i] != c[i]) { printf("MISMATCH at %d\n", i); return 1; }
        printf("naive ok\n");
    }
    return 0;
}
