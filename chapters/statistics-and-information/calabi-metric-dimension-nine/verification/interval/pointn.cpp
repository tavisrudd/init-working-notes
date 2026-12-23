// Second certificate, one n at a time, in the original variable k. Start: Taylor series at 0 with the majorant
// |p_j| <= (4/3) rho^-j, |b_j| <= (1/2) rho^-j, rho=(n+4)/8 (proof by induction in ../README.md). Then A=V, B=V'/V, L=log V:
//   A'=AB, B'=B((n-1)/k - nB - A), L'=B, interval Taylor steps, no parameter scaling, no mu.
// (1) continuation of V along [0, i*H] proves h > H.  (2) the two arcs x1 -> x1+i tau, tau < H, give different values of n log V.
// usage: pointn n x1 x2 tau H [NW]   (n is the interval of half width NW about the double that atof returns;
// integers and 10.5 are exact, 9.7, 9.71 and the like are read as a neighbouring double, printed with 17 digits)
#include "iv.hpp"
static const int N = 26;
struct S { Z A, B, L; };   // enclosures; each step uses the mean-value form about the midpoint, with the 2x2 Jacobian over the box
struct D { Z v, d[2]; D() {} D(Z a) : v(a) {} };
inline D operator+(D a, const D &b) { a.v = a.v + b.v; for (int i = 0; i < 2; i++) a.d[i] = a.d[i] + b.d[i]; return a; }
inline D operator-(D a, const D &b) { a.v = a.v - b.v; for (int i = 0; i < 2; i++) a.d[i] = a.d[i] - b.d[i]; return a; }
inline D operator*(const D &a, const D &b) { D r; r.v = a.v * b.v; for (int i = 0; i < 2; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i]; return r; }
inline D operator*(I c, D a) { a.v = c * a.v; for (int i = 0; i < 2; i++) a.d[i] = c * a.d[i]; return a; }
Z midz(Z a) { return Z(I(a.re.mid()), I(a.im.mid())); }
template <class T> void coeffs(I n, Z k0, double R, T A0, T B0, T *a, T *b, T *l) {
  T s[N + 2]; Z s0 = inv(k0), m = -(I(R) * s0), c0 = s0; for (int j = 0; j <= N; j++) { s[j] = T((n - I(1.0)) * c0); c0 = m * c0; }
  a[0] = A0; b[0] = B0; l[0] = T(Z(0.0));
  for (int j = 0; j < N; j++) { T x(Z(0.0)), y(Z(0.0)); for (int i = 0; i <= j; i++) { x = x + a[i] * b[j - i]; y = y + b[i] * (s[j - i] - n * b[j - i] - a[j - i]); }
    I c = I(R) / I(j + 1.0); a[j + 1] = c * x; b[j + 1] = c * y; l[j + 1] = c * b[j]; } }
template <class T> T horner(const T *c, Z z) { T r = c[N]; for (int j = N - 1; j >= 0; j--) r = r * T(z) + c[j]; return r; }
void start(I n, double x0, bool imag, S &u) {
  const int J = 60; I p[J + 1], b[J + 1]; p[0] = I(1.0); b[0] = I(0.0);
  for (int j = 1; j <= J; j++) { I s = I(2.0 * j - 1) * p[j - 1]; for (int i = 1; i < j; i++) s = s - n * b[i] * b[j - i]; b[j] = s / (n + I(2.0 * j));
    I t(0.0); for (int i = 1; i <= j; i++) t = t + b[i] * p[j - i]; p[j] = t / I(2.0 * j); }
  I q = imag ? I(x0) * I(x0) : -(I(x0) * I(x0)), P = p[J], Q = b[J]; for (int j = J - 1; j >= 0; j--) { P = P * q + p[j]; Q = Q * q + b[j]; }
  I r = I(8.0) * I(x0) * I(x0) / (n + I(4.0)), t(1.0); if (!(r.hi < 0.5)) throw Fail("start radius"); for (int j = 0; j <= J; j++) t = t * r; t = t / (I(1.0) - r);
  P = P + pm((t * I(4.0) / I(3.0)).hi); Q = Q + pm(t.hi); Z k = imag ? Z(I(0.0), I(x0)) : Z(I(x0)); u.A = k * Z(P); u.B = Z(I(1.0) + Q) / k; u.L = Z(0.0); }
bool step(S &u, I n, Z k0, Z k1, double R) {
  I q = I(R) / I(mig(k0)); if (!(q.hi < 0.9)) return false;
  double eta = 1e-3 * std::min(1.0, mig(u.B)); if (!(eta > 1e-8)) throw Fail("B too small"); if (!(mag(u.A) < 1e6 && mag(u.B) < 1e8)) throw Fail("blow-up");
  Z a[N + 2], b[N + 2], l[N + 2]; coeffs<Z>(n, k0, R, u.A + ball(eta), u.B + ball(eta), a, b, l);   // tails on the box enlarged by eta
  I P(0.0), Q(0.0); for (int j = 0; j <= N; j++) { P = P + I(mag(a[j])); Q = Q + I(mag(b[j])); } P = I(P.hi); Q = I(Q.hi);
  I two(2.0), f = I(R) / I(N + 1.0), Dd = (n - I(1.0)) / (I(mig(k0)) - I(R)); I ta = f * two * P * two * Q, tb = f * two * Q * (Dd + n * two * Q + two * P);
  if (!(ta.hi <= P.lo()) || !(tb.hi <= Q.lo())) return false;
  Z z = (k1 - k0) * Z(inv(I(R))); I r(mag(z)); if (!(r.hi <= 0.6)) return false; I rp(1.0); for (int j = 0; j <= N; j++) rp = rp * r;
  Z er[3] = {ball((ta * rp).hi), ball((tb * rp).hi), ball((f * two * Q * rp).hi)}; double g[3] = {(ta * rp / I(eta)).hi, (tb * rp / I(eta)).hi, (f * two * Q * rp / I(eta)).hi};
  Z ca = midz(u.A), cb = midz(u.B), da = u.A - ca, db = u.B - cb; coeffs<Z>(n, k0, R, ca, cb, a, b, l);
  D xa(u.A), xb(u.B), A[N + 2], B[N + 2], L[N + 2]; xa.d[0] = xb.d[1] = Z(1.0); coeffs<D>(n, k0, R, xa, xb, A, B, L);
  D j[3] = {horner<D>(A, z), horner<D>(B, z), horner<D>(L, z)}; Z v[3] = {horner<Z>(a, z), horner<Z>(b, z), horner<Z>(l, z)};
  for (int i = 0; i < 3; i++) v[i] = v[i] + er[i] + (j[i].d[0] + ball(g[i])) * da + (j[i].d[1] + ball(g[i])) * db;
  u.A = v[0]; u.B = v[1]; u.L = u.L + v[2]; return true; }
long nst = 0;
void line(S &u, I n, double x, double y, double X, double Y) { double R = 0.4; int g = 0;
  while (x != X || y != Y) { if (++g > 20000) throw Fail("steps"); double dx = X - x, dy = Y - y, len = std::hypot(dx, dy), st = 0.3 * R, nx, ny;
    if (len <= st) nx = X, ny = Y; else { nx = dx == 0 ? X : x + dx / len * st; ny = dy == 0 ? Y : y + dy / len * st; }
    if (step(u, n, Z(I(x), I(y)), Z(I(nx), I(ny)), R)) { x = nx; y = ny; R *= 1.3; nst++; } else { R *= 0.8; if (R < 1e-6) { fprintf(stderr, "stuck at %g %g: A %g+-%.1e B %g+-%.1e\n", x, y, u.A.re.mid(), u.A.re.wid(), u.B.re.mid(), u.B.re.wid()); throw Fail("step stuck"); } } } }
int main(int c, char **v) { init_iv(); double nw = c > 6 ? atof(v[6]) : 0; I n = I(atof(v[1])) + pm(nw); double x1 = atof(v[2]), x2 = atof(v[3]), tau = atof(v[4]), H = atof(v[5]);
  try { if (!(tau < H && x1 > 0.5 && x1 < x2)) throw Fail("path"); S u; start(n, 0.5, true, u); line(u, n, 0, 0.5, 0, H); double PH = u.A.im.lo(), w = u.A.im.wid();
    start(n, 0.5, false, u); line(u, n, 0.5, 0, x1, 0); u.L = Z(0.0); S d = u; line(d, n, x1, 0, x1, tau); line(u, n, x1, 0, x2, 0); line(u, n, x2, 0, x2, tau); line(u, n, x2, tau, x1, tau);
    Z D = n * (u.L - d.L); if (!(mig(D) > 0)) throw Fail("difference contains 0");
    printf("CERTIFIED n in %s: h > %s (P there %s, width %s), tau %s; n*dlogV re %s im %s; V: %s vs %s (real parts), steps %ld\n", show(n, "%.17g").c_str(), dn(H, "%.10g").c_str(), dn(PH, "%.4f").c_str(),
      up(w, "%.1e").c_str(), v[4], show(D.re, "%.8f").c_str(), show(D.im, "%.8f").c_str(), show(u.A.re, "%.6f").c_str(), show(d.A.re, "%.6f").c_str(), nst);
  } catch (Fail &f) { printf("FAILED n=%s: %s\n", v[1], f.what()); return 1; } }
