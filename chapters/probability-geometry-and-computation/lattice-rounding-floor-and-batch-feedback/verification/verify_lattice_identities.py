"""Exact rational verification of A_2 fixed-offset errors (n=1,2,3,4,9) and pointwise check of A_d coset-sawtooth identities (d=2..5).

Checks:
1. Exact polygonal integration in rational basis coordinates (u = u1*b1 + u2*b2, |u|^2 = u1^2 + u1*u2 + u2^2)
   for A_2 (unit root length, M = 5/36):
   - n=1: M = 5/36
   - n=2, offsets (0, b1/2): exact MSE = 1/18 = (8/5) * M/4
   - n=3, 3-coset offsets (0, v0, 2*v0): exact MSE = 1/36 = (9/5) * M/9
   - n=4, 2x2 grid: exact MSE = 1/72 = (8/5) * M/16
   - n=9, 3x3 grid (= 3-coset x m=3): exact MSE = 1/324 = (9/5) * M/81
2. Pointwise floating-point check (max residual < 1e-14) of the A_d coset-sawtooth identity
   and staggered n=(d+1)m construction for d=2,3,4,5.
"""
from fractions import Fraction as F
import math
import numpy as np


# --- Part 1: Exact rational polygonal integration on A_2 ---

def norm_sq_a2(u1: F, u2: F) -> F:
    return u1 * u1 + u1 * u2 + u2 * u2


def q_a2_exact(u1: F, u2: F) -> tuple[F, F]:
    """Exact nearest lattice point in A_2 in basis coordinates (b1, b2)."""
    c1 = round(float(u1))
    c2 = round(float(u2))
    best = None
    best_pt = (F(0), F(0))
    for d1 in (-1, 0, 1):
        for d2 in (-1, 0, 1):
            p1, p2 = F(c1 + d1), F(c2 + d2)
            d = norm_sq_a2(u1 - p1, u2 - p2)
            if best is None or d < best:
                best = d
                best_pt = (p1, p2)
    return best_pt


def clip_polygon_halfplane(poly, a: F, b: F, c: F):
    """Clip convex polygon (list of (F, F)) to half-plane a*x + b*y <= c."""
    if not poly:
        return []
    out = []
    n = len(poly)
    for i in range(n):
        p1 = poly[i]
        p2 = poly[(i + 1) % n]
        v1 = a * p1[0] + b * p1[1] - c
        v2 = a * p2[0] + b * p2[1] - c
        in1 = v1 <= 0
        in2 = v2 <= 0
        if in1:
            out.append(p1)
        if in1 != in2:
            t = v1 / (v1 - v2)
            ix = p1[0] + t * (p2[0] - p1[0])
            iy = p1[1] + t * (p2[1] - p1[1])
            out.append((ix, iy))
    return out


def split_polygon_by_line(poly, a: F, b: F, c: F):
    """Split convex polygon by line a*x + b*y = c into up to two polygons of positive area."""
    p_le = clip_polygon_halfplane(poly, a, b, c)
    p_ge = clip_polygon_halfplane(poly, -a, -b, -c)
    res = []
    for p in (p_le, p_ge):
        if len(p) >= 3 and poly_area(p) > 0:
            res.append(p)
    return res


def poly_area(poly) -> F:
    s = F(0)
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2


def integrate_quad_triangle(p0, p1, p2, c1: F, c2: F) -> F:
    """Exact integral of |(u1 - c1, u2 - c2)|^2_{A2} over triangle (p0, p1, p2).
    For any quadratic Q(x) on triangle T of area A:
    int_T Q(x) dx = (A/3) * (Q(m01) + Q(m12) + Q(m20)) where mij are edge midpoints (exact for degree <= 2!)."""
    area = abs((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])) / 2
    m01 = ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2)
    m12 = ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2)
    m20 = ((p2[0] + p0[0]) / 2, (p2[1] + p0[1]) / 2)
    qsum = sum(norm_sq_a2(m[0] - c1, m[1] - c2) for m in (m01, m12, m20))
    return area * qsum / 3


def exact_a2_mse(shifts_basis: list[tuple[F, F]]) -> F:
    """Compute exact rational MSE of centered offsets on A_2 (unit root length)."""
    n = len(shifts_basis)
    mx = sum(s[0] for s in shifts_basis) / n
    my = sum(s[1] for s in shifts_basis) / n
    shifts = [(s[0] - mx, s[1] - my) for s in shifts_basis]

    # Collect all Voronoi wall lines intersecting [0, 1]^2 for each shift (s1, s2):
    # Since lambda . w_j in (1/2) Z, the bisecting hyperplanes are (u + s) . w_j in (1/2) Z:
    # 2(u1+s1) + (u2+s2) in Z,  (u1+s1) + 2(u2+s2) in Z,  -(u1+s1) + (u2+s2) in Z.
    lines = set()
    for s1, s2 in shifts:
        for a, b, shift_val, lo, hi in [
            (F(2), F(1), 2 * s1 + s2, 0, 3),
            (F(1), F(2), s1 + 2 * s2, 0, 3),
            (F(-1), F(1), -s1 + s2, -1, 1),
        ]:
            k_min = math.floor(float(lo + shift_val)) - 1
            k_max = math.ceil(float(hi + shift_val)) + 1
            for k in range(k_min, k_max + 1):
                c = F(k) - shift_val
                if lo < c < hi:
                    lines.add((a, b, c))

    # Partition [0, 1]^2 by all collected lines
    polys = [[(F(0), F(0)), (F(1), F(0)), (F(1), F(1)), (F(0), F(1))]]
    for a, b, c in sorted(lines):
        new_polys = []
        for p in polys:
            new_polys.extend(split_polygon_by_line(p, a, b, c))
        polys = new_polys

    # Integrate |(1/n) sum_i Q(u + s_i) - u|^2 over each polygon
    total = F(0)
    total_area = F(0)
    for p in polys:
        cx = sum(v[0] for v in p) / len(p)
        cy = sum(v[1] for v in p) / len(p)
        q1 = F(0)
        q2 = F(0)
        for s1, s2 in shifts:
            p1, p2 = q_a2_exact(cx + s1, cy + s2)
            q1 += p1
            q2 += p2
        q1 /= n
        q2 /= n
        total_area += poly_area(p)
        for i in range(1, len(p) - 1):
            total += integrate_quad_triangle(p[0], p[i], p[i + 1], q1, q2)
    assert total_area == F(1), f"Area mismatch: {total_area}"
    return total


print("=== Part 1: Exact rational MSE on A_2 (unit root length, M = 5/36) ===")
M_A2 = F(5, 36)
cases = [
    ("n=1 (single)", [(F(0), F(0))], F(5, 36)),
    ("n=2 (0, b1/2)", [(F(0), F(0)), (F(1, 2), F(0))], F(1, 18)),
    ("n=3 (3 cosets)", [(F(0), F(0)), (F(1, 3), F(1, 3)), (F(2, 3), F(2, 3))], F(1, 36)),
    ("n=4 (2x2 grid)", [(F(a, 2), F(b, 2)) for a in range(2) for b in range(2)], F(1, 72)),
    ("n=9 (3x3 grid)", [(F(a, 3), F(b, 3)) for a in range(3) for b in range(3)], F(1, 324)),
]
for label, shifts, expected in cases:
    val = exact_a2_mse(shifts)
    n = len(shifts)
    ratio = val / (M_A2 / (n * n))
    assert val == expected, f"{label}: got {val}, expected {expected}"
    print(f"{label:18s}: MSE = {val} (exact match), n^2*MSE = {val * n * n}, ratio to M/n^2 = {ratio} = {float(ratio):.6f}")


# --- Part 2: Pointwise check of A_d coset-sawtooth identity (d = 2..5) ---

def Q_Ad(pts):
    f = np.round(pts)
    s = np.sum(f, axis=1).astype(np.int64)
    diff = pts - f
    order = np.argsort(diff, axis=1)
    out = f.copy()
    for i in range(pts.shape[0]):
        delta = s[i]
        if delta > 0:
            out[i, order[i, :delta]] -= 1.0
        elif delta < 0:
            out[i, order[i, delta:]] += 1.0
    return out


def sawtooth(t):
    return 0.5 - (t - np.floor(t))


print("\n=== Part 2: Pointwise A_d coset-sawtooth and staggered n=(d+1)m check ===")
rng = np.random.default_rng(2026)
for d, m in [(2, 5), (3, 7), (4, 7), (5, 7)]:
    g1 = np.full(d + 1, 1.0 / (d + 1))
    g1[-1] = -d / (d + 1)
    cosets = np.array([r * g1 for r in range(d + 1)])
    b = np.arange(d + 1, dtype=np.float64) - d / 2.0  # b_j - b_i = j - i in {1..d}, coprime to m
    roots = []
    for i in range(d + 1):
        for j in range(i + 1, d + 1):
            w = np.zeros(d + 1)
            w[i] = 1.0
            w[j] = -1.0
            roots.append(w)
    roots = np.array(roots)
    u = rng.normal(size=(2000, d + 1))
    u -= u.mean(axis=1, keepdims=True)
    n = (d + 1) * m
    lhs = np.zeros_like(u)
    for k in range(m):
        for c in cosets:
            pts = u + (k / m) * b + c
            lhs += Q_Ad(pts) - pts
    lhs /= n
    rhs = np.zeros_like(u)
    for w in roots:
        rhs += sawtooth(m * (u @ w))[:, None] * w
    rhs /= n
    max_err = float(np.max(np.abs(lhs - rhs)))
    assert max_err < 1e-13, f"A_{d} mismatch: {max_err}"
    exact_mse = F(d * (d + 1), 12 * n * n)
    print(f"A_{d}, m={m}, n={n:2d}: max |LHS - RHS| = {max_err:.3e}, exact MSE = {exact_mse}")

print("\nALL CHECKS PASSED.")
