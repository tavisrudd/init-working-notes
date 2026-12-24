"""Checks two recorded simulations from their output; standard library only.
  check_sim.py data DATA REWEIGHT   the two routes to the evidence with data agree within 4.5 standard errors
  check_sim.py rates RATES          at n = 0 the exponential proposal accepts with probability prod (1 - lambda/lambda_j);
                                    the tangent proposal is never below the bound of the theorem
"""
import json
import math
import sys

rows = lambda f: [json.loads(x) for x in open(f)]
bad = 0
if sys.argv[1] == 'data':
    for a, b in zip(rows(sys.argv[2]), rows(sys.argv[3]), strict=True):
        s = (a['Z'] / b['Z'] - 1) / math.hypot(a['rel_se'], b['rel_se'])
        ok = a['n'] == b['n'] and abs(s) < 4.5
        bad += not ok
        print('ok ' if ok else 'BAD', f"n={a['n']:g} h^2={a['h2']:.3f} accepted={a['A'] / a['M']:.4f} Z={a['Z']:.4e} other route {b['Z']:.4e} difference {s:+.2f} standard errors")
else:
    low = math.inf
    for r in rows(sys.argv[2]):
        m, k = r['min'], r['other']
        bound = math.factorial(m - 1) / math.factorial(m + k - 1) * math.exp(-0.5772156649 * (m - 1) - 0.7965995993 * k)
        ok = r['tangent'] >= bound - 5 * math.sqrt(bound / r['M'])
        low = min(low, r['tangent'] / bound)
        if r['n'] == 0:
            p = (r['delta'] / (0.5 + r['delta']))**k
            ok &= abs(r['exponential'] - p) < 5 * math.sqrt(p * (1 - p) / r['M']) + 1e-5
        bad += not ok
        if not ok:
            print('BAD', r)
    print(f'smallest ratio of measured acceptance to the bound: {low:.2f}')
print('all in order' if not bad else f'{bad} bad lines')
sys.exit(bool(bad))
