#pragma once
// xor.hpp — XOR convolution, same three steps as conv(): transform, multiply pointwise, transform
// back and divide by the length. The transform is the Walsh-Hadamard one, which diagonalises XOR the
// way the NTT diagonalises ordinary addition.
//   vector<ll> c = xor_conv(a, b);      // c[k] = sum over x xor y == k of a[x]*b[y]
// Both inputs are zero-padded to the next power of two; the result has that length. Values must fit
// in 64 bits: entries grow like sum(a)*sum(b), so keep the inputs small or reduce them yourself.
#include <vector>
using namespace std;
typedef long long ll;

inline void wht(vector<ll> &a) {                 // in place, self-inverse up to the factor size()
    int n = (int)a.size();
    for (int len = 1; len < n; len <<= 1)
        for (int i = 0; i < n; i += len << 1)
            for (int j = 0; j < len; j++) {
                ll u = a[i + j], v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
}

inline vector<ll> xor_conv(vector<ll> a, vector<ll> b) {
    if (a.empty() || b.empty()) return {};
    size_t n = 1;
    while (n < a.size() + b.size() - 1) n <<= 1;
    a.resize(n), b.resize(n);
    wht(a), wht(b);
    for (size_t i = 0; i < n; i++) a[i] *= b[i];
    wht(a);
    for (ll &x : a) x /= (ll)n;
    return a;
}
