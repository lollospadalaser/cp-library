// Complete example: mat.hpp for the n-th Fibonacci number mod 1e9+7 by matrix exponentiation.
//
// Input:
//   n            1 <= n <= 10^18
// Output:
//   F(n) mod 1e9+7, with F(1) = F(2) = 1
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_mat.cpp -o ex_mat
#include "mat.hpp"
#include <cstdio>

int main() {
    long long n;
    if (scanf("%lld", &n) != 1) return 1;
    Mat<2> A;
    A[0][0] = 1, A[0][1] = 1, A[1][0] = 1;
    printf("%d\n", A.pow(n - 1)[0][0].val());

    if (n <= 5000) {
        mint<> f1 = 1, f2 = 1;
        for (long long i = 3; i <= n; i++) { mint<> f3 = f1 + f2; f1 = f2, f2 = f3; }
        mint<> want = (n <= 2) ? mint<>(1) : f2;
        if (want.val() != A.pow(n - 1)[0][0].val()) { printf("MISMATCH\n"); return 1; }
        printf("recurrence ok\n");
    }
    return 0;
}
