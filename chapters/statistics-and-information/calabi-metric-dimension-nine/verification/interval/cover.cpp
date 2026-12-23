// Second certificate for all real n >= 11, uniform in e = n^{-1/2}. It shares no code with ../arb.
// Variables (not the X, rho of ../arb): W = V/V_*, w = (W-1)/e, b = k V'/(e V), t = (k/k_* - 1)/e, L = n log W.
//   b' = -b(b+t+w+e t w)/(1+e t),  w' = e b(1+e w)/(1+e t),  L' = b/(1+e t),  b(0)=mu, w(0)=L(0)=0.  Regular at e = 0.
// mu is enclosed by backward shooting: with y = 1-e*s the scalar equation db/ds = -b(s-b)/((1-e s)(1+e b)) preserves order, and the
// true solution satisfies s < b and b(b-s) < (1-e s)(1+e b) for 0<s<1/e. A trial mu whose solution leaves below (above) is a strict
// lower (upper) bound. The loop around the branch point is run in two arcs from x1 to x1+i*tau; L must return the same value on both
// if V extends holomorphically to the strip |Im t| < theta, theta^2 > (1+e^2)(1+4e^2)/(e^2(1+2e^2)).
// Method: Taylor series of degree N on a disc, tail by a majorant induction (see step()). usage: cover E0 E1 CELL
#include "iv.hpp"
#include <vector>
#include <cstring>
static const int N = 22;
struct D { Z v, d[3]; D() {} D(Z a) : v(a) {} D(double a) : v(a) {} };          // value and partials in (b0, w0, e)
inline D operator+(D a, const D &b) { a.v = a.v + b.v; for (int i = 0; i < 3; i++) a.d[i] = a.d[i] + b.d[i]; return a; }
inline D operator-(D a) { a.v = -a.v; for (int i = 0; i < 3; i++) a.d[i] = -a.d[i]; return a; }
inline D operator*(const D &a, const D &b) { D r; r.v = a.v * b.v; for (int i = 0; i < 3; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i]; return r; }
inline D operator*(I c, D a) { a.v = c * a.v; for (int i = 0; i < 3; i++) a.d[i] = c * a.d[i]; return a; }
inline D inv(const D &a) { D r; r.v = inv(a.v); Z q = -(r.v * r.v); for (int i = 0; i < 3; i++) r.d[i] = q * a.d[i]; return r; }
static double up(Z a) { return mag(a); }
// Taylor coefficients of (b,w,L) in z=(t-t0)/R from the recurrence; L(t0)=0.
template <class T> void coeffs(T b0, T w0, T e, Z t0, double R, T *b, T *w, T *L, T &s0) {
  T s[N + 2], tw[N + 2], g[N + 2], bg[N + 2], bs[N + 2], t(t0); s0 = inv(T(1.0) + e * t); T ratio = -(I(R) * (e * s0));
  b[0] = b0; w[0] = w0; L[0] = T(0.0); s[0] = s0; for (int j = 1; j <= N; j++) s[j] = ratio * s[j - 1];
  for (int j = 0; j < N; j++) {
    tw[j] = t * w[j]; if (j) tw[j] = tw[j] + I(R) * w[j - 1];
    g[j] = b[j] + w[j] + e * tw[j]; if (j == 0) g[j] = g[j] + t; if (j == 1) g[j] = g[j] + T(R);
    T x(0.0), y(0.0), p(0.0), r(0.0); for (int i = 0; i <= j; i++) { x = x + b[i] * g[j - i]; y = y + b[i] * s[j - i]; } bg[j] = x; bs[j] = y;
    for (int i = 0; i <= j; i++) { p = p + bg[i] * s[j - i]; r = r + bs[i] * w[j - i]; }
    I c = I(R) / I(j + 1.0); L[j + 1] = c * y; b[j + 1] = -(c * p); w[j + 1] = c * (e * (y + e * r)); } }
// Majorant induction: let P,Q bound the absolute coefficient sums through degree N. While all sums stay below 2P,2Q the coefficient of
// degree j>N of b is R/j times one of b*g*s, so the b tail is at most R/(N+1)*2P*(2P+T+2Q+|e|T*2Q)*S; similarly for w, L. If the
// bounds are <= P,Q the induction closes, and all series converge on |z|<=1 with these tails.
bool tails(Z b0, Z w0, Z e, Z t0, double R, double *tl) {
  Z b[N + 2], w[N + 2], L[N + 2], s0; coeffs<Z>(b0, w0, e, t0, R, b, w, L, s0); I E(up(e)), S(up(s0)), q = E * I(R) * S; if (!(q.hi < 0.9)) return false;
  I P(0.0), Q(0.0); for (int j = 0; j <= N; j++) { P = P + I(up(b[j])); Q = Q + I(up(w[j])); } P = I(P.hi); Q = I((Q + I(0.01)).hi);
  I Sg = S / (I(1.0) - q), T = I(up(t0)) + I(R), two(2.0), f = I(R) * Sg / I(N + 1.0);
  I tb = f * two * P * (two * P + T + two * Q + E * T * two * Q), tq = f * E * two * P * (I(1.0) + E * two * Q);
  if (!(tb.hi <= P.lo()) || !(tq.hi <= Q.lo())) return false; tl[0] = tb.hi; tl[1] = tq.hi; tl[2] = (f * two * P).hi; return true; }
template <class T> T horner(const T *c, Z z) { T r = c[N]; for (int j = N - 1; j >= 0; j--) r = r * T(z) + c[j]; return r; }
Z midz(Z a) { return Z(I(a.re.mid()), I(a.im.mid())); }
// State = c + A*xi + r, xi=(mu-mu0, e-e0) with |xi_i| <= x[i], c and A points, r a radius (mean-value form of the flow).
struct S { Z c[3], A[3][2]; double r[3]; double x[2]; double e0; };
Z boxof(const S &u, int i) { return u.c[i] + Z(pm(u.x[0])) * u.A[i][0] + Z(pm(u.x[1])) * u.A[i][1] + ball(u.r[i]); }
bool step(S &u, Z t0, Z t1, double R) {
  const double eta = 1e-3; Z z = (t1 - t0) * Z(inv(I(R))); I r(up(z)); if (!(r.hi <= 0.6)) return false;
  Z b0 = boxof(u, 0), w0 = boxof(u, 1), e = Z(I(u.e0) + pm(u.x[1])); double tl[3]; if (up(b0) > 1e3) throw Fail("blow-up");
  if (!tails(b0 + ball(eta), w0 + ball(eta), e + ball(eta), t0, R, tl)) return false;
  I rp(1.0); for (int j = 0; j <= N; j++) rp = rp * r; double er[3]; for (int i = 0; i < 3; i++) er[i] = (I(tl[i]) * rp).hi;
  Z pc[3][N + 2], s0; coeffs<Z>(u.c[0], u.c[1], Z(u.e0), t0, R, pc[0], pc[1], pc[2], s0);
  D dc[3][N + 2], ds; D db(b0), dw(w0), de(e); db.d[0] = dw.d[1] = de.d[2] = Z(1.0); coeffs<D>(db, dw, de, t0, R, dc[0], dc[1], dc[2], ds);
  S v = u; for (int i = 0; i < 3; i++) {
    Z c = horner<Z>(pc[i], z) + ball(er[i]); if (i == 2) c = c + u.c[2]; D J = horner<D>(dc[i], z);
    Z j0 = J.d[0] + ball((I(er[i]) / I(eta)).hi), j1 = J.d[1] + ball((I(er[i]) / I(eta)).hi), je = J.d[2] + ball((I(er[i]) / I(eta)).hi); // Cauchy in each parameter
    Z a0 = j0 * u.A[0][0] + j1 * u.A[1][0], a1 = j0 * u.A[0][1] + j1 * u.A[1][1] + je; if (i == 2) { a0 = a0 + u.A[2][0]; a1 = a1 + u.A[2][1]; }
    v.c[i] = midz(c); v.A[i][0] = midz(a0); v.A[i][1] = midz(a1);
    I rr = I(up(c - v.c[i])) + I(up(a0 - v.A[i][0])) * I(u.x[0]) + I(up(a1 - v.A[i][1])) * I(u.x[1]) + I(up(j0)) * I(u.r[0]) + I(up(j1)) * I(u.r[1]);
    if (i == 2) rr = rr + I(u.r[2]); v.r[i] = rr.hi; }
  u = v; return true; }
struct P2 { double x, y; };
long nst = 0;
void line(S &u, P2 a, P2 c) {   // straight pieces between exact double points
  double R = 0.8; P2 p = a; int guard = 0;
  while (p.x != c.x || p.y != c.y) {
    if (++guard > 3000) throw Fail("too many steps");
    double dx = c.x - p.x, dy = c.y - p.y, len = std::hypot(dx, dy); P2 n; double st = 0.38 * R;
    if (len <= st) n = c; else { n.x = p.x + dx / len * st; n.y = p.y + dy / len * st; if (dx == 0) n.x = c.x; if (dy == 0) n.y = c.y; }
    if (step(u, Z(I(p.x), I(p.y)), Z(I(n.x), I(n.y)), R)) { p = n; R *= 1.4; if (R > 1.2) R = 1.2; nst++; } else { R *= 0.75; if (R < 1e-5) throw Fail("step"); } } }
// scalar backward equation, own Taylor step of order 1 with a priori box: b(s+h) in b + h*F(box)
// The flow is scalar and order preserving, so for a lower-bound test only the upper end of b is carried, and conversely.
int side1(double m, I e, int want);
int side(double m, I e) { int r = side1(m, e, -1); return r == -1 ? -1 : side1(m, e, 1) == 1 ? 1 : 0; }
int side1(double m, I e, int want) {   // -1: certified lower bound, +1: certified upper bound, 0: undecided
  I b(m); double s = 0; const int M = 14;
  try { while (s < 7) {
    I y = I(1.0) - e * I(s); if (!(y.lo() > 0.02)) return 0;
    if (b.hi < s) return -1;
    if ((b * (b - I(s)) - y * (I(1.0) + e * b)).lo() > 0) return 1;
    // Taylor in s: q = 1/((1-es)(1+eb)); solve D*b' = -b(s-b), D = (1-e s)(1+e b)
    double R = 0.12, h = 1.0 / 32; I c[M + 2], D[M + 2]; c[0] = b; bool ok = true;
    I y0 = y; for (int j = 0; j < M; j++) {
      D[j] = e * c[j] * y0 + (j == 0 ? y0 : I(0.0)); if (j) D[j] = D[j] - e * I(R) * (e * c[j - 1]); if (j == 1) D[j] = D[j] - e * I(R);
      I rh(0.0); for (int i = 0; i <= j; i++) rh = rh + c[i] * c[j - i]; rh = rh - I(s) * c[j]; if (j) rh = rh - I(R) * c[j - 1];
      rh = rh * I(R); for (int i = 1; i <= j; i++) rh = rh - D[i] * I((double)(j - i + 1)) * c[j - i + 1];
      c[j + 1] = rh / (D[0] * I(j + 1.0)); }
    // remainder: complex Picard box |b-b0|<=r on |s'-s|<=R gives a holomorphic solution, |c_j R^j| <= r (Cauchy)
    double r = 0.35; I b0(b.mag()), rr(r); I dm = (y0 - e * I(R)) * (I(1.0) + e * (I(b.lo()) - rr)); if (!(dm.lo() > 0)) return 0;
    I sup = (b0 + rr) * (I(up(Z(I(s) - b))) + I(R) + rr) / dm; if (!((sup * I(R)).hi <= r)) return 0;
    I z = I(h) / I(R), rp(1.0); for (int j = 0; j <= M; j++) rp = rp * z;
    I v = c[M]; for (int j = M - 1; j >= 0; j--) v = v * z + c[j];
    b = v + pm((rr * rp / (I(1.0) - z)).hi); b = want < 0 ? I(b.hi) : I(b.lo()); s = (s * 64 + 2) / 64; (void)ok; if (b.lo() <= 0) return b.hi < s ? -1 : 0;
  } } catch (Fail &) { return 0; } return 0; }
I mu(I e) {
  double lo = 0.5, hi = 1.3; if (side(lo, e) != -1 || side(hi, e) != 1) throw Fail("mu start");
  double a = lo, c = hi; for (int i = 0; i < 30; i++) { double m = 0.5 * (a + c); int r = side(m, e); if (r == -1) a = m; else c = m; } lo = a;
  a = lo; c = hi; for (int i = 0; i < 30; i++) { double m = 0.5 * (a + c); int r = side(m, e); if (r == 1) c = m; else a = m; } hi = c;
  if (side(lo, e) != -1 || side(hi, e) != 1) throw Fail("mu"); return I(lo, hi); }
double fit(double e, const double *v) { static const double X[6] = {0, .14142, .22361, .28868, .31623, .33}; int i = 0; while (i < 4 && e > X[i + 1]) i++;
  return v[i] + (v[i + 1] - v[i]) * (e - X[i]) / (X[i + 1] - X[i]); }
static double q3(double x) { return std::nearbyint(x * 1024) / 1024; }
double gmin = 1e9, gmu = 0, gmarg = 1e9;
bool cell(double e0, double e1, bool verb) {
  static const double RE[6] = {1.916, 1.5556, 1.3187, 1.1224, 1.0378, 1.0}, IM[6] = {2.8164, 3.2590, 3.4711, 3.6142, 3.6683, 3.69};
  I e(e0, e1); double em = 0.5 * (e0 + e1), xr = fit(em, RE), yi = fit(em, IM);
  I e2 = sqr(e); double th = e1 > 0 ? (sqrtI((I(1.0) + e2) * (I(1.0) + I(4.0) * e2) / (I(1.0) + I(2.0) * e2)) / I(e1)).lo() : 1e9;
  double x1 = q3(xr - 0.8), x2 = q3(xr + 0.9), tau = q3(std::min(yi + 0.8, yi + 0.6 * (th - yi)));
  if (!(tau < th)) throw Fail("tau not below theta"); if (!(0 < x1 && x1 < x2)) throw Fail("paths must stay in Re t > 0");
  I m = mu(e); S u; for (int k = 0; k < 3; k++) { u.c[k] = Z(0.0); u.r[k] = 0; u.A[k][0] = u.A[k][1] = Z(0.0); }
  double m0 = m.mid(); u.e0 = em; u.c[0] = Z(m0); u.A[0][0] = Z(1.0); u.x[0] = (m - I(m0)).mag(); u.x[1] = (e - I(em)).mag();
  P2 o{0, 0}, a{x1, 0}, b{x2, 0}, c{x2, tau}, d{x1, tau};
  line(u, o, a); for (int k = 0; k < 1; k++) { u.c[2] = Z(0.0); u.A[2][0] = u.A[2][1] = Z(0.0); u.r[2] = 0; }
  S v = u; line(v, a, d); line(u, a, b); line(u, b, c); line(u, c, d);
  Z D = (u.c[2] - v.c[2]) + Z(pm(u.x[0])) * (u.A[2][0] - v.A[2][0]) + Z(pm(u.x[1])) * (u.A[2][1] - v.A[2][1]) + ball(u.r[2]) + ball(v.r[2]); double g = mig(D); if (!(g > 0)) throw Fail("difference contains 0");
  gmin = std::min(gmin, g); gmu = std::max(gmu, m.wid()); gmarg = std::min(gmarg, (I(th) - I(tau)).lo());
  if (verb) printf("  e %s mu %s x1 %s x2 %s tau %s theta> %s  dL re %s im %s\n", show(e, "%.8f").c_str(), show(m, "%.8f").c_str(), dn(x1, "%.10g").c_str(), dn(x2, "%.10g").c_str(),
    dn(tau, "%.10g").c_str(), dn(th, "%.4f").c_str(), show(D.re, "%.4f").c_str(), show(D.im, "%.4f").c_str());
  return true; }
int main(int c, char **v) { init_iv(); double E0 = atof(v[1]), E1 = atof(v[2]), W = atof(v[3]); double a = E0, w = W; long k = 0; setvbuf(stdout, 0, _IOLBF, 0);
  while (a < E1) { double b = a + w; if (b > E1) b = E1; bool ok = false; try { ok = cell(a, b, k % 40 == 0); } catch (Fail &f) { if (w < 2e-7) { printf("FAILED at e=%.10f: %s\n", a, f.what()); return 1; } }
    if (ok) { a = b; k++; w = std::min(W, w * 1.3); } else w *= 0.6; }
  if (!(a >= E1)) return 1;
  printf("CERTIFIED all e in [%s, %s]: cells %ld, steps %ld, min |difference| %s, max width mu %s, min theta-tau %s\n", v[1], v[2], k, nst, dn(gmin, "%.5f").c_str(), up(gmu, "%.2e").c_str(), dn(gmarg, "%.4f").c_str()); }
