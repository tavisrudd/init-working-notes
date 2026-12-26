#!/usr/bin/env python3
"""Integer certificate for the example with a forgotten label: W_{1/2}(P) < W_{1/2}(Q).

Input: forgotten_label.json, two pairs of polynomials with decimal coefficients (multiples of 10^-9, so exact integers here).
f = (f0, f1), degree 60: tables for P, constant on the two constant strings and on the six others, given by the masses of these classes;
f(0) = (-1/20, 21/20).  b = (b0, b1): functionals on the pair laws of three bits, by their values on "equal" and "different".
All numbers are integers in units of 1/U, U = 10^9 * 2^40. Every rounding is counted in an error bound, so the output is a proof:
 1. Nodes z_k, one for each of N equal arcs (cells) of the circle. Checked in integers: 0 <= 1 - |z_k|^2 <= 2^-38, and consecutive
    nodes turn left and are at most 1/6300 apart. So every point of the circle is within STEP = 1/12000 of one of the two nodes
    around it. The first N/2 nodes have y > 0, the others y < 0. The two nodes on each side of a jump take the larger of the
    two norms, so a point next to a jump is covered whichever of its two neighbours is the nearer one.
 2. Horner's scheme with truncation; the error per polynomial is at most ERR units (computed below).
 3. Moduli are rounded up with isqrt. Between nodes a polynomial changes by at most STEP * sum m |c_m| (all points have |z| <= 1).
Run: python3 -B forgotten_label.py      (standard library, a few seconds)
"""
import json, math, os
from fractions import Fraction as Q
S = 40; U = 10**9 << S; B = 1 << 60                      # values in units 1/U, nodes in units 1/B
N = 40000
here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, 'forgotten_label.json')))
def intco(v):                                            # decimal -> exact integer in units 1/U
    q = Q(repr(v)) * 10**9; assert q.denominator == 1; return int(q) << S
F, G = [[[tuple(intco(t) for t in v) for v in r] for r in data[k]] for k in ('f', 'b')]
assert F[0][0] == (-U // 20, 0) and F[1][0] == (U // 20 * 21, 0) and U % 20 == 0

nodes = []
for k in range(N):
    a = 2 * math.pi * (k + .5) / N; r = 1 - 2**-40       # a little inside the circle
    nodes.append((int(r * math.cos(a) * 2**53) << 7, int(r * math.sin(a) * 2**53) << 7))
GAP, STEP = Q(1, 6300), Q(1, 12000)                      # 2 pi / 40000 = 1.5708e-4 < 1/6300; half of 1/6300 is < 1/12000
for k in range(N):
    x, y = nodes[k]; u, v = nodes[(k + 1) % N]
    assert 0 <= B * B - x * x - y * y <= B * B >> 38
    assert x * v - y * u > 0 and x * u + y * v > 0
    assert (u - x)**2 + (v - y)**2 <= GAP**2 * B * B
x, y = nodes[0]; assert x > 0 < y
x, y = nodes[N // 2 - 1]; assert x < 0 < y
x, y = nodes[N // 2]; assert x < 0 and y < 0
x, y = nodes[N - 1]; assert x > 0 > y
assert all((y > 0) == (k < N // 2) for k, (x, y) in enumerate(nodes))

def mod(p): return math.isqrt(p[0]**2 + p[1]**2) + 1     # upper bound
def horner(co, z):
    x, y = z; a = b = 0
    for c, d in reversed(co): a, b = ((a * x - b * y) >> 60) + c, ((a * y + b * x) >> 60) + d
    return a, b
ERR = 2 * 70                                             # each step truncates by < 1 in each part, |z| <= 1, 61 steps: < 61 * sqrt 2
up = lambda a, b: -(-a // b)
def normV(v): return mod(v[0]) + mod(v[1])
def normC(v):
    s = (3 * v[0][0] + v[1][0], 3 * v[0][1] + v[1][1]); return max(mod(v[1]), up(mod(s) + 2 * mod(v[1]), 3))
def dualV(v):
    s = (v[0][0] + 2 * v[1][0], v[0][1] + 2 * v[1][1]); return max(mod(v[0]), up(mod(s), 3))
def dualC(v): return max(mod(v[0]), up(mod(v[0]) + 2 * mod(v[1]), 3))

def sup(co, on, off, strong):
    top = 0
    for k, z in enumerate(nodes):
        v = [horner(p, z) for p in co]; near = min(k % (N // 2), N // 2 - 1 - k % (N // 2)) < 2
        top = max(top, strong(v) if near else on(v) if k < N // 2 else off(v))
    lip = sum(m * mod(c) for p in co for m, c in enumerate(p))
    return Q(top + 2 * ERR, U) + STEP * Q(lip, U)        # every norm used is at most the sum of the two moduli

WP = sup(F, normV, normC, normV)
s = sup(G, dualV, dualC, dualC); tri = Q(G[1][0][0], U) / s
WQ = 1 + Q(1, 10) * (tri - 1)
a, b, c = Q(10616, 10000), Q(16220, 10000), Q(10622, 10000)
print(f'W(P) <= {float(WP):.6f} < {a}; W(triangle) >= {float(tri):.6f} > {b}; W(Q) >= {float(WQ):.6f} >= {c}')
assert WP < a and tri > b and WQ >= c > a
# rate: log a / log c < r = 992/1000  <=>  a^1000 < c^992
best = next(r for r in range(900, 1001) if WP.limit_denominator(10**7) + Q(1, 10**6) < 2 and
            (WP.limit_denominator(10**7) + Q(1, 10**6))**1000 < (WQ.limit_denominator(10**7) - Q(1, 10**6))**r)
print(f'rate from P to Q at most {best}/1000')
