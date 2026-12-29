"""Independently verify the rational lower bound for every N=2 pattern."""

from pathlib import Path
from fractions import Fraction as F
from itertools import combinations_with_replacement as combinations
import json

if not __debug__:
    raise RuntimeError("Assertions required")
data = json.loads(Path("exact_n2_cert.out").read_text())
assert [case["W"] for case in data["cases"]] == [2, 3, 4, 5]
for case in data["cases"]:
    w = case["W"]
    bound = F(3 * w - 1, 2 * w * w)
    patterns = set(
        (l, r)
        for l in combinations(range(w), w)
        for r in combinations(range(w), w)
        if l[0] == 0 and r[-1] == w - 1 and all(i <= j for i, j in zip(l, r))
    )
    for entry in case["duals"]:
        l, r = zip(*entry["LR"])
        patterns.remove((l, r))
        v = [F(x).limit_denominator(100000) for x in entry["y_ub"]]
        assert max(v) <= 0
        y = iter(v)
        assert len(entry["y_eq"]) == 1
        e = F(entry["y_eq"][0]).limit_denominator(100000)
        a = [e] * w
        c = [0] * w
        t = 0
        for j in range(w - 1):
            z = next(y)
            c[j] += z
            c[j + 1] -= z
        for k in range(w):
            x = next(y)
            z = next(y)
            for i in range(k):
                a[i] += z - x
            a[k] += z
            c[l[k]] += x
            c[r[k]] -= z
            t -= x + z
            e -= z
            for j in range(l[k], r[k]):
                v0 = next(y)
                c[j + 1] += v0
                c[j] -= v0
                a[k] += v0
                t -= 2 * v0
        assert (
            next(y, None) is None
            and max(a) <= 0
            and all(i == 0 for i in c)
            and t <= 1
            and e >= bound
        ), (w, l, r, a, c, t, e)
    assert not patterns
    print(w, len(case["duals"]), bound)
