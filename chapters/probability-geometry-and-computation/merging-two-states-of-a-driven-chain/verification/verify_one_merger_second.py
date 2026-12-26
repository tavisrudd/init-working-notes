#!/usr/bin/env python3
"""Independent second verification of the quadratic-residue witnesses and upper bound constant.

Shares no code with verify_one_merger.py. Pure Python 3 standard library only,
deterministic, single-threaded.

Independently checks:
  1. The explicit X_QR witnesses for p = 7, 23, 31, 103 directly from the
     determinant equation ad - bc = 1 (mod p), deleting arcs (a,b) -> (c,d)
     with a != 0, c != 0, c * a^{-1} in Delta_R:
       - half condition (no antipodal pair, size (p^2 - 1)/2);
       - orientation condition (no loops, no antiparallel arcs);
       - exact fraction 1/4 deleted;
       - (P1) no common out- or in-neighbour for adjacent vertices, and
         (P2) at most one common out- or in-neighbour for non-adjacent pairs;
       - exact uniform weighted degree W across all n vertices (Fraction);
       - connectivity of the value-0 graph (BFS for p = 7, 23, 31; degree
         threshold >= (n-1)/2 for p = 103);
       - exact Fraction bounds c(n,n-1) <= 1 - 4/n + 16/(p(p+1)(3p-5)) and
         delta_n <= 16/(p(p+1)(3p-5));
       - direct all-pairs K*_{ij} computation from the scale-structure block
         definition for p = 7 and p = 23.
  2. Independent 60-digit Decimal certification of the fixed point
     q^2 - 8q + 4 = 0 via Newton's method, the upper bound constant
     sqrt(2)/(sqrt(3)-1) = (sqrt(6)+sqrt(2))/2, the family floor 4*sqrt(2)/3,
     and the witness ceiling bounds (with exact gap at p = 103).

Usage:
  python3 -B verify_one_merger_second.py > verify_one_merger_second.txt
  python3 -B verify_one_merger_second.py --check
"""

from collections import deque
from contextlib import redirect_stdout
from decimal import Decimal, ROUND_CEILING, getcontext
from fractions import Fraction
import io
from pathlib import Path
import sys

WITNESSES = (
    (7, (1,)),
    (23, (1, 3, 8)),
    (31, (1, 4, 8, 18)),
    (103, (1, 8, 13, 16, 18, 25, 28, 33, 49, 58, 63, 82, 92)),
)


def mod_inv(x: int, p: int) -> int:
    return pow(x, p - 2, p)


def build_qr_graph_from_det(p: int, delta_r: tuple):
    squares = frozenset((t * t) % p for t in range(1, p))
    assert (p - 1) not in squares
    verts = []
    for a in range(p):
        if a in squares:
            for b in range(p):
                verts.append((a, b))
        elif a == 0:
            for b in squares:
                verts.append((0, b))
    n = len(verts)
    assert n == (p * p - 1) // 2
    pos = {pt: k for k, pt in enumerate(verts)}
    for a, b in verts:
        assert ((-a) % p, (-b) % p) not in pos

    # Solve a*d - b*c = 1 (mod p) independently for out-arcs of each vertex
    sq_sorted = sorted(squares)
    dr = frozenset(delta_r)
    out_full = [[] for _ in range(n)]
    out_kept = [set() for _ in range(n)]
    in_kept = [set() for _ in range(n)]
    removed = 0
    total = 0
    for u, (a, b) in enumerate(verts):
        if a != 0:
            ai = mod_inv(a, p)
            # c = 0: -b*c = 0 != 1, so we get a*d = 1 => d = a^{-1} (in squares)
            w = pos[(0, ai)]
            assert (a * ai - b * 0) % p == 1
            out_full[u].append(w)
            out_kept[u].add(w)
            in_kept[w].add(u)
            total += 1
            # c in squares: d = (1 + b*c) * a^{-1}
            for c in sq_sorted:
                d = ((1 + b * c) * ai) % p
                w = pos[(c, d)]
                assert (a * d - b * c) % p == 1
                out_full[u].append(w)
                total += 1
                if (c * ai) % p in dr:
                    removed += 1
                else:
                    out_kept[u].add(w)
                    in_kept[w].add(u)
        else:
            # a = 0: -b*c = 1 => c = -b^{-1}, not a square (p = 3 mod 4), so zero out-arcs
            assert ((-mod_inv(b, p)) % p) not in squares
    assert total == n * p // 2
    assert 4 * removed == total
    return verts, out_kept, in_kept, total, removed


def check_witness(p: int, delta_r: tuple):
    verts, out_k, in_k, total, removed = build_qr_graph_from_det(p, delta_r)
    n = len(verts)
    # Check orientation (no loops, no antiparallel arcs)
    for u in range(n):
        assert u not in out_k[u]
        assert out_k[u].isdisjoint(in_k[u])

    # Check (P1) and (P2)
    if p <= 31:
        # Exhaustive check over every unordered pair {u, v}
        for u in range(n):
            ou, iu = out_k[u], in_k[u]
            for v in range(u + 1, n):
                common = len(ou & out_k[v]) + len(iu & in_k[v])
                if v in ou or v in iu:
                    assert common == 0
                else:
                    assert common <= 1
        p1p2_mode = "all_pairs"
    else:
        # Exact check via midpoint enumeration with flat pair keys
        adj = {u * n + v if u < v else v * n + u for u in range(n) for v in out_k[u]}
        seen = set()
        for mid in range(n):
            for group in (sorted(out_k[mid]), sorted(in_k[mid])):
                m = len(group)
                for a in range(m):
                    u_base = group[a] * n
                    for b in range(a + 1, m):
                        key = u_base + group[b]
                        assert key not in adj
                        assert key not in seen
                        seen.add(key)
        p1p2_mode = "midpoint_exact"

    # Check exact uniform weighted degree on ALL n vertices
    w_bridge = Fraction(3 * p - 5, 4 * (p - 1))
    assert Fraction(0) < w_bridge < Fraction(1)
    weights = {}
    for u in range(n):
        for v in out_k[u]:
            weights[(u, v)] = w_bridge if verts[v][0] == 0 else Fraction(1)
    w_target = Fraction(p * (3 * p - 5), 4 * (p - 1))
    for u in range(n):
        deg_w = sum(weights[(u, v)] for v in out_k[u]) + sum(weights[(v, u)] for v in in_k[u])
        assert deg_w == w_target
    total_w = sum(weights.values())
    assert total_w == Fraction(n, 2) * w_target

    # Check connectivity of the value-0 complement
    if p <= 31:
        vis = [False] * n
        vis[0] = True
        bfs = deque([0])
        seen_cnt = 1
        while bfs:
            u = bfs.popleft()
            used = out_k[u] | in_k[u]
            for v in range(n):
                if v != u and not vis[v] and v not in used:
                    vis[v] = True
                    seen_cnt += 1
                    bfs.append(v)
        assert seen_cnt == n
        conn_mode = "bfs"
    else:
        for u in range(n):
            zero_deg = n - 1 - len(out_k[u]) - len(in_k[u])
            assert 2 * zero_deg >= n - 1
        conn_mode = "min_deg>=(n-1)/2"

    delta_bound = Fraction(16, p * (p + 1) * (3 * p - 5))
    assert delta_bound == Fraction(2, 1) / (n * w_target)
    c_bound = Fraction(1) - Fraction(4, n) + delta_bound
    assert c_bound == (total_w - 2 * w_target + 1) / total_w

    # Direct scale-structure K* evaluation across all mergers for p = 7, 23
    if p in (7, 23):
        # Singleton blocks: value-0 pairs first, then w_bridge arcs, then weight-1 arcs
        block_of = {}
        b_idx = 0
        for u in range(n):
            for v in range(u + 1, n):
                if v not in out_k[u] and v not in in_k[u]:
                    block_of[(u, v)] = block_of[(v, u)] = (b_idx, Fraction(0))
                    b_idx += 1
        for (u, v), wt in sorted(weights.items()):
            if wt == w_bridge:
                block_of[(u, v)] = (b_idx, wt)
                b_idx += 1
        for (u, v), wt in sorted(weights.items()):
            if wt == Fraction(1):
                block_of[(u, v)] = (b_idx, wt)
                b_idx += 1
        best_kept = Fraction(0)
        for i in range(n):
            for j in range(i + 1, n):
                if p == 7:
                    kept = sum(
                        wt for (u, v), wt in weights.items()
                        if u != i and u != j and v != i and v != j
                    )
                else:
                    # Exact complement of singleton-singleton edges: incident arcs at i or j
                    incident = (
                        sum(weights[(i, v)] for v in out_k[i])
                        + sum(weights[(v, i)] for v in in_k[i])
                        + sum(weights[(j, v)] for v in out_k[j])
                        + sum(weights[(v, j)] for v in in_k[j])
                    )
                    if (i, j) in weights:
                        incident -= weights[(i, j)]
                    elif (j, i) in weights:
                        incident -= weights[(j, i)]
                    kept = total_w - incident
                # Pair ({i, j}, {k}) for every common out-neighbour or common in-neighbour
                for k in out_k[i] & out_k[j]:
                    e1, e2 = (i, k), (j, k)
                    kept += block_of[e1][1] if block_of[e1][0] < block_of[e2][0] else block_of[e2][1]
                for k in in_k[i] & in_k[j]:
                    e1, e2 = (k, i), (k, j)
                    kept += block_of[e1][1] if block_of[e1][0] < block_of[e2][0] else block_of[e2][1]
                if kept > best_kept:
                    best_kept = kept
        assert best_kept / total_w == c_bound
        kstar_note = "all_mergers_K*=ok"
    else:
        kstar_note = "bound_from_P1_P2=ok"

    getcontext().prec = 60
    ratio = Decimal(delta_bound.numerator) * Decimal(n) * Decimal(n).sqrt() / Decimal(delta_bound.denominator)
    ratio_ceil = ratio.quantize(Decimal("0.000001"), rounding=ROUND_CEILING)
    print(
        f"  p={p:3d} n={n:4d}: total={total:6d} removed={removed:5d} "
        f"P1P2={p1p2_mode} conn={conn_mode} W={w_target} "
        f"delta<={delta_bound} c<={c_bound} ceil(n^1.5*delta)<={ratio_ceil} {kstar_note}"
    )
    return ratio


def check_constants():
    getcontext().prec = 60
    # Newton's method for q^2 - 8q + 4 = 0 starting at q = 0.5
    q = Decimal("0.5")
    for _ in range(15):
        q = q - (q * q - Decimal(8) * q + Decimal(4)) / (Decimal(2) * q - Decimal(8))
    assert abs(q * q - Decimal(8) * q + Decimal(4)) < Decimal("1e-55")
    w = Decimal(1) - q
    f = (Decimal(1) - w) / Decimal(2)
    c_main = Decimal(2) * Decimal(2).sqrt() / (Decimal(1) + w)
    c_closed = (Decimal(6).sqrt() + Decimal(2).sqrt()) / Decimal(2)
    assert abs(c_main - c_closed) < Decimal("1e-55")
    assert abs(c_closed * c_closed - (Decimal(2) + Decimal(3).sqrt())) < Decimal("1e-55")
    c_floor = Decimal(4) * Decimal(2).sqrt() / Decimal(3)
    assert abs(f - (Decimal(2) - Decimal(3).sqrt())) < Decimal("1e-55")
    c_ceil = c_closed.quantize(Decimal("0.000001"), rounding=ROUND_CEILING)
    f_exact = c_floor.quantize(Decimal("0.000001"))
    # Verify threshold 258^3 > (90 / (2 * 0.648))^3 independently
    assert Fraction(258, 1) > Fraction(90, 1) / (2 * Fraction(648, 1000))
    assert Fraction(258, 1) > 2 * (Fraction(71, 1) + Fraction(58, 1)) - 1
    print(f"  q={q:.15f}, w={w:.15f}, (1-w)/2={f:.15f}")
    print(f"  upper_bound=(sqrt(6)+sqrt(2))/2={c_closed:.15f} (ceil6={c_ceil})")
    print(f"  family_floor=4*sqrt(2)/3={c_floor:.15f} (round6={f_exact})")
    print(f"  258 > 90/1.296 and 129/258 = 1/2: ok")
    return c_closed, c_floor


def run_all():
    print("=== Independent check 1: X_QR witnesses from ad - bc = 1 (mod p) ===")
    ratios = {}
    for p, dr in WITNESSES:
        ratios[p] = check_witness(p, dr)
    print("=== Independent check 2: asymptotic constants (60-digit Decimal) ===")
    c_closed, c_floor = check_constants()
    assert ratios[23] < Decimal(2)
    assert ratios[31] < c_closed
    assert ratios[103] > c_floor
    gap = ratios[103] - c_floor
    print(f"  comparisons: n=264 < 2 (ok), n=480 < {c_closed:.6f} (ok), n=5304 - floor = {gap:.6f}")


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        buf = io.StringIO()
        with redirect_stdout(buf):
            run_all()
        got = buf.getvalue()
        expected = Path(__file__).resolve().with_suffix(".txt")
        if got != expected.read_text():
            sys.exit(f"CHECK FAIL: output differs from {expected.name}")
        print(f"CHECK OK: regenerated output matches {expected.name} byte-for-byte")
    elif len(sys.argv) == 1:
        run_all()
    else:
        sys.exit("Usage: verify_one_merger_second.py [--check]")


if __name__ == "__main__":
    main()
