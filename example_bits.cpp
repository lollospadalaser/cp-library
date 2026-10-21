// Complete example: bits.hpp for the bit-parallel LCS length.
//
// Input:
//   two lines, each a string of lowercase letters (length <= 100000)
// Output:
//   the LCS length, and "dp ok" when the same length is recomputed by the plain O(nm) DP
//   (the DP only runs for lengths <= 3000, otherwise it is skipped).
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_bits.cpp -o ex_bits
#include "bits.hpp"
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

static int lcs_plain(const std::string &a, const std::string &b) {
    int n = a.size(), m = b.size();
    vector<int> nxt(m + 1, 0), cur(m + 1, 0);
    for (int i = n - 1; i >= 0; i--) {
        cur[m] = 0;
        for (int j = m - 1; j >= 0; j--)
            cur[j] = (a[i] == b[j]) ? nxt[j + 1] + 1 : max(nxt[j], cur[j + 1]);
        swap(cur, nxt);
    }
    return nxt[0];
}

int main() {
    string a, b;
    if (!(cin >> a >> b)) return 1;
    Bits<100001> match[26], S;
    for (int j = 0; j < (int)b.size(); j++) match[b[j] - 'a'].set(j);
    for (char c : a) {
        Bits<100001> X = match[c - 'a'] | S;
        Bits<100001> Y = S << 1;
        Y.set(0);
        S = X & ~(X - Y);
    }
    printf("%d\n", S.count());

    if (a.size() <= 3000 && b.size() <= 3000) {
        int want = lcs_plain(a, b);
        if (want != S.count()) { printf("MISMATCH\n"); return 1; }
        printf("dp ok\n");
    }
    return 0;
}
