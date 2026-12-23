// Outward-rounded interval arithmetic on IEEE doubles. No external
// library. The FPU is switched to round-upward once (init_iv); an interval stores
// hi and nlo = -lo, so every bound is computed by an upward-rounded operation.
// Any non-finite bound throws immediately: no test can be passed by NaN or infinity.
// Compile with -O2 -frounding-math -ffp-contract=off (x86-64, SSE2).
#pragma once
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <algorithm>
// Decimal output of a bound: dn rounds towards minus infinity, up towards plus infinity (glibc follows the rounding mode).
inline std::string dn(double x, const char *f) { char s[64]; fesetround(FE_DOWNWARD); snprintf(s, sizeof s, f, x); fesetround(FE_UPWARD); return s; }
inline std::string up(double x, const char *f) { char s[64]; fesetround(FE_UPWARD); snprintf(s, sizeof s, f, x); return s; }
struct Fail : std::runtime_error { using std::runtime_error::runtime_error; };
inline void init_iv() {
  if (fesetround(FE_UPWARD)) { puts("no rounding"); exit(2); }
  volatile double a = 1, b = 1e-30, c = a + b; volatile double d = -a, e = d + b;
  if (!(c > 1) || !(e > -1)) { puts("rounding mode inactive"); exit(2); }
}
struct I {
  double nlo, hi;
  I() : nlo(0), hi(0) {}
  I(double x) : nlo(-x), hi(x) { chk(); }
  I(double l, double h) : nlo(-l), hi(h) { chk(); if (l > h) throw Fail("reversed"); }
  static I raw(double nl, double h) { I r; r.nlo = nl; r.hi = h; r.chk(); return r; }
  void chk() const { if (!(std::fabs(nlo) < 1e300) || !(std::fabs(hi) < 1e300)) throw Fail("nonfinite"); }
  double lo() const { return -nlo; }
  double mag() const { return std::max(std::fabs(nlo), std::fabs(hi)); }
  double mid() const { return 0.5 * (hi - nlo); }
  double wid() const { return hi + nlo; }
};
inline I operator+(I a, I b) { return I::raw(a.nlo + b.nlo, a.hi + b.hi); }
inline I operator-(I a) { return I::raw(a.hi, a.nlo); }
inline I operator-(I a, I b) { return I::raw(a.nlo + b.hi, a.hi + b.nlo); }
inline I operator*(I a, I b) {
  double al = -a.nlo, bl = -b.nlo;
  double h = std::max(std::max(a.hi * b.hi, a.nlo * b.nlo), std::max(al * b.hi, a.hi * bl));
  double n = std::max(std::max(a.nlo * b.hi, a.hi * b.nlo), std::max((-a.hi) * b.hi, al * b.nlo));
  return I::raw(n, h);
}
inline I inv(I a) {
  if (!(a.lo() > 0) && !(a.hi < 0)) throw Fail("division by zero interval");
  return I::raw((-1.0) / a.hi, 1.0 / a.lo());   // upper bounds of -1/hi and 1/lo
}
inline I operator/(I a, I b) { return a * inv(b); }
inline I sqrtI(I a) {                              // sqrt is correctly rounded in SSE2
  if (a.lo() < 0) throw Fail("sqrt");
  double h = std::sqrt(a.hi);
  double l = -std::nextafter(-std::sqrt(a.lo()), 0.0);   // one ulp down
  l = std::nextafter(l, 0.0); if (l < 0) l = 0;
  return I::raw(-l, h);
}
inline I sqr(I a) { double m = a.mag(); double h = m * m; double l = 0;
  if (a.lo() > 0) l = -((-a.lo()) * a.lo()); else if (a.hi < 0) l = -((-a.hi) * a.hi);
  return I::raw(-l, h); }
inline I hull(I a, I b) { return I::raw(std::max(a.nlo, b.nlo), std::max(a.hi, b.hi)); }
inline I pm(double r) { return I::raw(r, r); }     // [-r,r], r>=0
inline std::string show(I a, const char *f) { return "[" + dn(a.lo(), f) + "," + up(a.hi, f) + "]"; }
struct Z { I re, im; Z() {} Z(I a) : re(a), im(0.0) {} Z(double a) : re(a), im(0.0) {} Z(I a, I b) : re(a), im(b) {} };
inline Z operator+(Z a, Z b) { return Z(a.re + b.re, a.im + b.im); }
inline Z operator-(Z a, Z b) { return Z(a.re - b.re, a.im - b.im); }
inline Z operator-(Z a) { return Z(-a.re, -a.im); }
inline Z operator*(Z a, Z b) { return Z(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
inline Z operator*(I a, Z b) { return Z(a * b.re, a * b.im); }
inline I norm2(Z a) { return sqr(a.re) + sqr(a.im); }
inline Z inv(Z a) { I d = inv(norm2(a)); return Z(a.re * d, -(a.im * d)); }
inline Z operator/(Z a, Z b) { return a * inv(b); }
inline double mag(Z a) { return sqrtI(norm2(a)).hi; }   // upper bound of |a|
inline double mig(Z a) { return sqrtI(norm2(a)).lo(); } // lower bound of |a|
inline Z ball(double r) { return Z(pm(r), pm(r)); }
