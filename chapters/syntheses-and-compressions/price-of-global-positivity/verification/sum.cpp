// Integer upper sum for the symmetric Gaussian quadrature. No floating point.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using u64 = uint64_t;
using wide = unsigned __int128;
constexpr u64 Z = 1ULL<<36, E = 1ULL<<42, step = Z/512;
struct Node { u64 a, b, w; };
int main() {
    std::ios::sync_with_stdio(false);
    u64 e;
    std::cin >> e;
    assert(e <= E); // e/E bounds exp(-1/512) from above
    std::vector<u64> tab(218*512+1);
    tab[0] = E;
    for (size_t i=1; i<tab.size(); ++i)
        tab[i] = (wide(tab[i-1])*e + E-1)/E;
    unsigned n;
    while (std::cin >> n) {
        assert(n>0 && n<4096);
        std::vector<Node> v(n);
        u64 weight=0;
        for (auto &x : v) {
            std::cin >> x.a >> x.b >> x.w;
            assert(std::cin && x.a<=68*Z && x.b<=9*Z && x.w<=Z);
            weight += x.w;
        }
        assert(weight<=36*Z); // sum <= (36*Z)^2 E < 2^125
        wide sum=0;
        for (unsigned i=0; i<n; ++i) {
            auto x=v[i];
            for (unsigned j=0; j<=i; ++j) {
                auto y=v[j];
                u64 z=x.a+y.a+wide(x.b)*y.b/Z; // lower exponent argument
                u64 k=z/step, d=z%step;
                // Convex chord, rounded up. k <= 217*512 by the input bounds.
                u64 exp_hi=(wide(tab[k])*(step-d)+wide(tab[k+1])*d+step-1)/step;
                sum += wide(x.w)*y.w*exp_hi*(i==j ? 1 : 2);
            }
        }
        std::cout << u64(sum>>64) << ' ' << u64(sum) << std::endl;
    }
}
