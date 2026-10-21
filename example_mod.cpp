// Complete example: mint.hpp for binomial coefficients modulo 1e9+7.
//
// Input:
//   n k          n, k <= 10^6
// Output:
//   C(n, k) mod 1e9+7, and "pascal ok" when the same value is recomputed with Pascal's rule.
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_mod.cpp -o ex_mod
#include "mint.hpp"
#include <cstdio>
#include <vector>

int main() {
    int n, k;
    if (scanf("%d %d", &n, &k) != 2) return 1;
    using Z = mint<>;

    vector<Z> fac(n + 1), ifac(n + 1);
    fac[0] = 1;
    for (int i = 1; i <= n; i++) fac[i] = fac[i - 1] * i;
    ifac[n] = fac[n].inv();
    for (int i = n; i > 0; i--) ifac[i - 1] = ifac[i] * i;
    Z c = (k < 0 || k > n) ? Z(0) : fac[n] * ifac[k] * ifac[n - k];
    printf("%d\n", c.val());

    if (n <= 2000) {
        vector<Z> row(n + 1);
        row[0] = 1;
        for (int i = 1; i <= n; i++)
            for (int j = i; j > 0; j--) row[j] += row[j - 1];
        if (row[k].val() != c.val()) { printf("MISMATCH\n"); return 1; }
        printf("pascal ok\n");
    }
    return 0;
}
