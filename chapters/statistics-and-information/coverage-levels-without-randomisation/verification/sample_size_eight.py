"""The gap for sample size m = 8, M = 9: every nonzero integer array d on the vectors a >= 1 of length j, sum M, has max |P_d| > M!/M^M, for j = 2 to 8.

P_d(t) = sum_a (M!/prod a_i!) d_a t^a on the simplex. Reduction used by the certificate: let D = max |d_a| >= 1. After a
permutation of the variables and a sign, d_c = D with c nonincreasing. Write v_c for the minimum of max |P_d| over REAL d with
d_c = 1 and |d_a| <= 1. If v_c > M!/M^M, all D are done. If only v_c > M!/(2 M^M), all D >= 2 are done, and for D = 1 a tree
splits the entries over -1, 0, 1. A leaf has integer weights w_b at points b/|b| with min over the box of sum w_b P(b/|b|) >
(M!/M^M) sum |w_b|.

Check: python3 sample_size_eight.py check          (exact integers, no solver, standard library only; about two seconds)
Build: python3 sample_size_eight.py build 9 j FILE (made the files; floating-point linear programs of scipy only choose the weights)
"""
import json, math, os, random, sys

def compositions(total, parts):
    if parts == 1:
        return [(total,)]
    return [(x,) + rest for x in range(1, total - parts + 2) for rest in compositions(total - x, parts - 1)]

def multinomial(a):
    r, s = 1, 0
    for x in a:
        s += x
        r *= math.comb(s, x)
    return r

def margin(M, A, box, weights, half=False):
    """Exact test: True if the leaf holds with bound M!/M^M (or half of it)."""
    den = 1
    for b, _ in weights:
        assert min(b) >= 0 and sum(b) > 0 and len(b) == len(A[0])
        den = math.lcm(den, sum(b) ** M)
    low = 0
    for a, (lo, hi) in zip(A, box):
        r = multinomial(a) * sum(w * math.prod(x ** y for x, y in zip(b, a)) * (den // sum(b) ** M) for b, w in weights)
        low += min(r * lo, r * hi)
    return low * M ** M * (2 if half else 1) > math.factorial(M) * sum(abs(w) for _, w in weights) * den

def check_tree(M, A, box, node):
    if 'w' in node:
        assert margin(M, A, box, node['w']), 'leaf fails'
        return 1
    i, n = node['i'], 0
    assert box[i] == (-1, 1)
    for v, child in zip((-1, 0, 1), node['c']):
        n += check_tree(M, A, box[:i] + [(v, v)] + box[i + 1:], child)
    assert len(node['c']) == 3
    return n

def check(path):
    data = json.load(open(path))
    M, j = data['M'], data['j']
    A = compositions(M, j)
    tops = [a for a in A if list(a) == sorted(a, reverse=True)]
    assert sorted(tuple(x['top']) for x in data['cases']) == sorted(tops)
    n = 0
    for case in data['cases']:
        i = A.index(tuple(case['top']))
        box = [(-1, 1)] * len(A)
        box[i] = (1, 1)
        if 'w' in case['tree']:
            assert margin(M, A, box, case['tree']['w']), 'leaf fails'
            n += 1
        else:
            assert margin(M, A, box, case['half'], half=True), 'half bound fails'
            n += check_tree(M, A, box, case['tree'])
    print(f'M={M} j={j}: {len(A)} entries, {len(tops)} cases, {n} leaves: every nonzero integer array exceeds M!/M^M')
    return M, j

def build(M, j, path):
    import numpy as np
    from scipy.optimize import linprog
    random.seed(1)
    A = compositions(M, j)
    pts = {tuple(b) for s in range(j, M + 4) for b in compositions(s, j)}
    if j == 2:
        pts |= set(compositions(120, 2))
    if j == 3:
        pts |= set(compositions(30, 3))
    pts = sorted(pts)
    if len(pts) > 2500:
        pts = random.sample(pts, 2500)
    kappa = math.factorial(M) / M ** M
    G = np.array([[multinomial(a) * math.prod((x / sum(b)) ** y for x, y in zip(b, a)) / kappa for a in A] for b in pts])
    g, n = G.shape
    Aub = np.block([[G, -np.ones((g, 1))], [-G, -np.ones((g, 1))]])
    nodes = [0]

    def solve(box):
        nodes[0] += 1
        if nodes[0] > 3000:
            raise SystemExit(f'M={M} j={j}: too many nodes')
        r = linprog([0] * n + [1], A_ub=Aub, b_ub=np.zeros(2 * g), bounds=box + [(0, None)], method='highs')
        y = -r.ineqlin.marginals
        w = y[g:] - y[:g]
        w = np.rint(w / np.abs(w).max() * 10 ** 7).astype(int)
        return r.fun, r.x[:n], [[list(pts[i]), int(w[i])] for i in range(g) if w[i]]

    def tree(box):
        value, x, w = solve(box)
        if value > 1.0005:
            for sign in (1, -1):
                ww = [[b, sign * z] for b, z in w]
                if margin(M, A, box, ww):
                    return {'w': ww}
        free = [i for i in range(n) if box[i] == (-1, 1)]
        if not free:
            raise SystemExit(f'M={M} j={j}: array with grid maximum {value}: {dict(zip(A, x))}')
        i = max(free, key=lambda k: abs(x[k] - round(x[k])))
        return {'i': i, 'c': [tree(box[:i] + [(v, v)] + box[i + 1:]) for v in (-1, 0, 1)]}

    cases = []
    for top in [a for a in A if list(a) == sorted(a, reverse=True)]:
        box = [(-1, 1)] * n
        box[A.index(top)] = (1, 1)
        value, _, w = solve(box)
        case = {'top': top, 'tree': tree(box)}
        if 'w' not in case['tree']:
            case['half'] = next(ww for s in (1, -1) for ww in [[[b, s * z] for b, z in w]] if margin(M, A, box, ww, half=True))
        cases.append(case)
        print(M, j, top, 'real minimum / (M!/M^M) =', round(value, 4), 'nodes', nodes[0], flush=True)
    json.dump({'M': M, 'j': j, 'cases': cases}, open(path, 'w'), separators=(',', ':'))

if sys.argv[1] == 'build':
    build(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
else:
    here = os.path.dirname(os.path.abspath(__file__))
    done = [check(os.path.join(here, 'certificates', f'm-8-parts-{j}.json')) for j in range(2, 9)]
    assert done == [(9, j) for j in range(2, 9)]
    print('all numbers of parts from 2 to 8 are done for m = 8')
