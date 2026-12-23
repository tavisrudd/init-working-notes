"""The equation satisfied by the estimated odds ratio per unit dose, for three small data sets.

Logistic regression with an intercept: success probability a*x^b/(1+a*x^b) at dose b, with s of n successes.
The two score equations are cleared of denominators and the intercept a is eliminated by a resultant over Q.
Factors of the resultant that come only from points with 1+a*x^b = 0 are recognised by substitution and dropped.
Prints, for each data set: the remaining factor, its degree, its positive real roots, its Galois group over Q as
named by PARI, and the maximum likelihood estimate of x computed separately by Newton iteration in floating point.
Integer and rational arithmetic is exact. The Galois groups are computed by PARI (polgalois).

Run: uv run --with cypari==2.5.7 python estimates.py
"""
import math
from cypari import pari

DATA = [((0, 1, 2), (2, 3, 7), (10, 10, 10)),
        ((0, 1, 3), (2, 3, 7), (10, 10, 10)),
        ((0, 1, 2, 3), (2, 3, 4, 6), (9, 7, 8, 11))]


def equation(doses, s, n):
    # PARI needs the main variable first: x is the intercept odds, y the odds ratio.
    cells = range(len(doses))
    q = [f"(1+x*y^{b})" for b in doses]
    terms = []
    for j in cells:
        others = "*".join(q[k] for k in cells if k != j)
        terms.append(f"({n[j]}*x*y^{doses[j]}-{s[j]}*{q[j]})*{others}")
    e1 = pari("+".join(terms))
    e2 = pari("+".join(f"{doses[j]}*{terms[j]}" for j in cells))
    kept = []
    for p in pari.factor(pari.polresultant(e1, e2, "x"))[0]:
        if int(pari.poldegree(p)) == 0 or str(p) == "y":
            continue
        common = pari.gcd(pari(f"Mod(1,{p})*({e1})"), pari(f"Mod(1,{p})*({e2})"))
        for b in doses:
            while True:
                extra = pari.gcd(common, pari(f"Mod(1,{p})*(1+x*y^{b})"))
                if int(pari.poldegree(extra, "x")) <= 0:
                    break
                common = pari(f"({common})/({extra})")
        if int(pari.poldegree(common, "x")) >= 1:
            kept.append(pari.subst(p, "y", "x"))
    assert len(kept) == 1
    return kept[0]


def newton(doses, s, n):
    u = v = 0.0
    for _ in range(100):
        p = [1 / (1 + math.exp(-u - v * b)) for b in doses]
        g0 = sum(k - m * r for k, m, r in zip(s, n, p))
        g1 = sum(b * (k - m * r) for b, k, m, r in zip(doses, s, n, p))
        w = [m * r * (1 - r) for m, r in zip(n, p)]
        a, h, c = sum(w), sum(b * r for b, r in zip(doses, w)), sum(b * b * r for b, r in zip(doses, w))
        det = a * c - h * h
        u, v = u + (c * g0 - h * g1) / det, v + (a * g1 - h * g0) / det
    return math.exp(v)


for doses, s, n in DATA:
    f = equation(doses, s, n)
    roots = [float(r) for r in pari.polrootsreal(f) if float(r) > 0]
    print("doses", doses, "successes", s, "trials", n)
    print("  equation", f)
    print("  degree", pari.poldegree(f), " irreducible", bool(pari.polisirreducible(f)), " group", pari.polgalois(f)[3])
    print("  positive roots", ["%.10f" % r for r in roots], " Newton %.10f" % newton(doses, s, n))
