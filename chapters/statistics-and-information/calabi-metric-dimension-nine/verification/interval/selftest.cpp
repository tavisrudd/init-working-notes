// Random test of iv.hpp against 113-bit __float128 values computed in round-to-nearest: containment for + - * / sqrt, all sign patterns.
#include "iv.hpp"
#include <random>
typedef __float128 Q;
int main() { std::mt19937_64 g(7); std::uniform_real_distribution<double> U(-2, 2); long bad = 0, strict = 0, T = 2000000;
  for (long i = 0; i < T; i++) { fesetround(FE_TONEAREST); double a = U(g), b = U(g), c = U(g), d = U(g), l = std::min(a, b), h = std::max(a, b), l2 = std::min(c, d), h2 = std::max(c, d), x = l + (h - l) * .3, y = l2 + (h2 - l2) * .7;
    if (i % 3 == 0) { l = h = x = a; l2 = h2 = y = c; } if (x < l || x > h || y < l2 || y > h2) continue;
    Q xs[] = {x, l, h}, ys[] = {y, l2, h2}; init_iv(); I A(l, h), B(l2, h2); I r[3] = {A + B, A - B, A * B}; bool dv = B.lo() > 0 || B.hi < 0; I q; if (dv) q = A / B; I s = sqr(A); I rt; if (l > 0) rt = sqrtI(A); fesetround(FE_TONEAREST);
    for (Q X : xs) for (Q Y : ys) { Q v[3] = {X + Y, X - Y, X * Y}; for (int k = 0; k < 3; k++) if (v[k] < (Q)r[k].lo() || v[k] > (Q)r[k].hi) bad++; if (dv) { Q w = X / Y; if (w < (Q)q.lo() || w > (Q)q.hi) bad++; }
      if (X * X < (Q)s.lo() || X * X > (Q)s.hi) bad++; if (l > 0) { if ((Q)rt.lo() * rt.lo() > X || (Q)rt.hi * rt.hi < X) bad++; } }
    if (r[2].lo() < r[2].hi) strict++; }
  printf("violations %ld, nondegenerate products %ld of %ld\n", bad, strict, T); return bad != 0; }
