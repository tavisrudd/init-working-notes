"""Least orders and degrees of recurrences for sums of powers of binomial coefficients.

    A_s(n) = sum_k C(n,k)^s  and  B_s(n) = sum_k (-1)^k C(2n,k)^s.

A recurrence sum_{j=0}^r p_j(n) c(n+j) = 0 with deg p_j <= D is a solution of linear
equations in (r+1)(D+1) unknowns, one equation for each n. The script uses the
consecutive n = 12, 13, ..., with 40 more equations than unknowns, modulo the prime
P = 2^61 - 1, in exact integer arithmetic.

What is proved: a rational recurrence that is valid for all n >= 12 can be scaled to have
coprime integer coefficients, so it gives a nonzero solution modulo P. If there is none
modulo P, there is no recurrence of this order and degree.
What is only evidence: a nonzero solution modulo P does not prove that a recurrence exists.

For each sequence the script prints, for each order below the one in the theorem, the
largest degree excluded, and at the order of the theorem the least degree with a solution.
Only the standard library is used. Replay: python3 orders.py
"""
from math import comb

P = (1 << 61) - 1
START, SURPLUS, EXCLUDED = 12, 40, 30


def has_solution(c, r, degree):
    """Whether the equations for this order and degree have a nonzero solution modulo P."""
    unknowns = (r + 1) * (degree + 1)
    rows = []
    for n in range(START, START + unknowns + SURPLUS):
        powers = [pow(n, i, P) for i in range(degree + 1)]
        rows.append([c[n + j] * x % P for j in range(r + 1) for x in powers])
    rank = 0
    for column in range(unknowns):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            return True
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][column], -1, P)
        lead = rows[rank] = [x * inverse % P for x in rows[rank]]
        for i in range(rank + 1, len(rows)):
            if factor := rows[i][column]:
                rows[i] = [(a - factor * b) % P for a, b in zip(rows[i], lead)]
        rank += 1
    return False


def study(name, term, order, top):
    c = [term(n) % P for n in range(START + (order + 1) * (max(top, EXCLUDED) + 1) + SURPLUS + order + 1)]
    for r in range(1, order):
        # A recurrence of smaller degree is one of degree at most EXCLUDED.
        assert not has_solution(c, r, EXCLUDED), (name, r)
    least = next((d for d in range(top + 1) if has_solution(c, order, d)), None)
    lower = f'orders 1 to {order - 1}: none of degree <= {EXCLUDED}; ' if order > 1 else ''
    print(f'{name}: {lower}order {order}: least degree {least}')


for s in range(1, 9):
    study(f'A_{s}', lambda n: sum(comb(n, k) ** s for k in range(n + 1)), (s + 1) // 2, 24)
for s in range(2, 8):
    study(f'B_{s}', lambda n: sum((-1) ** k * comb(2 * n, k) ** s for k in range(2 * n + 1)), s // 2, 30)
