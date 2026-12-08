// Complete example: string matching with NTT instead of FFT (the cp-algorithms trick, translated).
//
// Input:
//   T
//   P            (P may contain '?' = wildcard, text is plain lowercase)
// Output:
//   every position i where P matches T[i..i+|P|-1], one per line
//   then "brute ok" when the same answer is recomputed by the O(nm) scan (small inputs only).
//
// Three ways, all exact (see README.md for the bound analysis):
//   A) no wildcards, 1 convolution:   match <=> sum_j (P[j]-T[i+j])^2 == 0
//   B) wildcards, one convolution per distinct letter of P: match <=> matches == |P| - #wildcards
//   C) wildcards, 3 convolutions:     match <=> sum_j P[j]*T[i+j]*(P[j]-T[i+j])^2 == 0
// B needs one prime (all values are small counts); C needs exact integers, so it uses conv_ll.
//
// Build: clang++ -std=c++17 -O2 -I ~/Desktop/Programmi/C++/libraries example_match.cpp -o ex_match
#include "conv3.hpp"
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

static bool wildc(char c) { return c == '?' || c == '*'; }   // both spellings of a wildcard

// A) squared differences: sum(P^2) + window(P..T^2) - 2*dot == 0. Exact while m*(sigma-1)^2 < mod.
static vector<int> match_sqdiff(const string &T, const string &P) {
    int n = T.size(), m = P.size();
    if (m > n) return {};
    vector<int> a(m), b(n);
    long long p2 = 0;
    for (int j = 0; j < m; j++) a[j] = P[j] - 'a', p2 += (long long)a[j] * a[j];
    for (int i = 0; i < n; i++) b[i] = T[n - 1 - i] - 'a';        // reversed text
    auto c = conv_arb(a, b, 998244353);                               // c[n-1-i] = sum_j P[j]*T[i+j]
    vector<long long> pre(n + 1, 0);
    for (int i = 0; i < n; i++) pre[i + 1] = pre[i] + (long long)(T[i] - 'a') * (T[i] - 'a');
    vector<int> res;
    for (int i = 0; i + m <= n; i++)
        if (p2 + (pre[i + m] - pre[i]) - 2 * (long long)c[n - 1 - i] == 0) res.push_back(i);
    return res;
}

// B) counting matches per letter: sum over letters of conv([P==c],[T==c]) == m - #wildcards.
static vector<int> match_count(const string &T, const string &P) {
    int n = T.size(), m = P.size();
    if (m > n) return {};
    int need = 0;
    for (char c : P) need += !wildc(c);
    vector<int> cnt(n - m + 1, 0);
    for (char ch = 'a'; ch <= 'z'; ch++) {
        if (P.find(ch) == string::npos) continue;                 // only letters P actually uses
        vector<int> a(m), b(n);
        for (int j = 0; j < m; j++) a[j] = (P[j] == ch);
        for (int i = 0; i < n; i++) b[i] = (T[n - 1 - i] == ch);
        auto c = conv_arb(a, b, 998244353);                           // counts, all <= m: exact with one prime
        for (int i = 0; i + m <= n; i++) cnt[i] += c[n - 1 - i];
    }
    vector<int> res;
    for (int i = 0; i + m <= n; i++) if (cnt[i] == need) res.push_back(i);
    return res;
}

// C) the cubic identity, exact: three convolutions with conv_ll (one prime would overflow).
static vector<int> match_wild(const string &T, const string &P) {
    int n = T.size(), m = P.size();
    if (m > n) return {};
    vector<long long> p1(m), p2(m), p3(m), t1(n), t2(n), t3(n);
    for (int j = 0; j < m; j++) {
        long long v = wildc(P[j]) ? 0 : P[j] - 'a' + 1;
        p1[j] = v, p2[j] = v * v, p3[j] = v * v * v;
    }
    for (int i = 0; i < n; i++) {
        long long v = wildc(T[i]) ? 0 : T[i] - 'a' + 1;
        t1[n - 1 - i] = v, t2[n - 1 - i] = v * v, t3[n - 1 - i] = v * v * v;
    }
    auto c3 = conv_ll(p3, t1), c22 = conv_ll(p2, t2), c1 = conv_ll(p1, t3);
    vector<int> res;
    for (int i = 0; i + m <= n; i++)
        if (c3[n - 1 - i] - 2 * c22[n - 1 - i] + c1[n - 1 - i] == 0) res.push_back(i);
    return res;
}

int main() {
    string T, P;
    if (!(cin >> T >> P)) return 1;
    bool wild = P.find('?') != string::npos || P.find('*') != string::npos;
    vector<int> res = wild ? match_count(T, P) : match_sqdiff(T, P);
    for (int i : res) printf("%d\n", i);
    if (res.empty()) printf("no match\n");

    if (T.size() <= 3000) {                                        // self-check
        vector<int> want;
        for (size_t i = 0; i + P.size() <= T.size(); i++) {
            bool ok = true;
            for (size_t j = 0; j < P.size() && ok; j++)
                if (!wildc(P[j]) && P[j] != T[i + j]) ok = false;
            if (ok) want.push_back(int(i));
        }
        if (want != res) { printf("MISMATCH vs brute force\n"); return 1; }
        if (wild && match_wild(T, P) != want) { printf("MISMATCH: cubic method disagrees\n"); return 1; }
        printf("brute ok\n");
    }
    return 0;
}
