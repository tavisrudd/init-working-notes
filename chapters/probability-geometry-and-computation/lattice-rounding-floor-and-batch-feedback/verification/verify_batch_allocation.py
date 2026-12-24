"""Exact integer verification of optimal batch-size allocation P*(n, r) and equal-cuts MSE."""
from fractions import Fraction as F
import math


def compositions(n: int, r: int):
    """All r-tuples of positive integers summing to n."""
    if r == 1:
        yield (n,)
        return
    for first in range(1, n - r + 2):
        for rest in compositions(n - first, r - 1):
            yield (first,) + rest


def prod_batch(b: tuple[int, ...]) -> int:
    return b[0] * math.prod(x + 1 for x in b[1:])


def formula_p_star(n: int, r: int) -> int:
    q, s = divmod(n + r - 1, r)
    return ((q + 1) ** s) * (q ** (r - s))


print("=== Part 1: Brute-force verification of P*(n, r) for all 1 <= r <= n <= 18 ===")
checked = 0
for n in range(1, 19):
    for r in range(1, n + 1):
        best = max(prod_batch(b) for b in compositions(n, r))
        expected = formula_p_star(n, r)
        assert best == expected, f"Mismatch at n={n}, r={r}: best={best}, expected={expected}"
        checked += 1
print(f"Verified P*(n, r) = (q+1)^s q^(r-s) across all {checked} pairs (1 <= r <= n <= 18).")

print("\n=== Part 2: Optimal batch schedules for n = 10 ===")
n = 10
for r in range(1, n + 1):
    p_star = formula_p_star(n, r)
    opts = [b for b in compositions(n, r) if prod_batch(b) == p_star]
    mse = F(1, 12 * p_star * p_star)
    minimax = F(1, 4 * p_star * p_star)
    print(f"r={r:2d}: P*={p_star:3d}, MSE={mse}, minimax={minimax}, example={opts[0]} (count={len(opts)})")

print("\nALL CHECKS PASSED.")
