#!/usr/bin/env python3
"""The largest price 1 + 2N for three people with two treatments and two answers each is 5/2.

  sh three_people.sh                       everything, a few seconds; needs rustc; the output is runs/three_people.txt
  python3 -B three_people.py --check       the certificates alone, without the completeness of the list

A compatible family is a vector of 27 correlations E[T], T in {0,1,2}^3: the mean of the product of the answers, as signs, of the
people i with T_i > 0, each of whom gets the treatment T_i - 1. The families form a polytope: the 64 probabilities
p(o|s) = (1/8) sum of (sign) E[T] are nonnegative, and E[000] = 1. The price is convex, so its maximum is at a vertex.
  rows     prints the 64 inequalities for extreme_rays.rs, which lists all extreme rays of the cone by double description
  classes  reads these rays from standard input. three_people.jsonl has one vertex from each of 46 classes, with a signed population and
           a functional. Checked for each: it is a vertex (the vanishing probabilities have rank 26); its orbit under the 3072
           symmetries (permute people, exchange treatments, exchange answers); the signed population has these correlations; the
           functional is at most 1 in absolute value on all 64 types; and total mass and value of the functional are the same number,
           which is therefore the price. The orbits are disjoint and together are the whole list.
Standard library, rational arithmetic."""
import itertools as it
import json
import sys
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

T3 = list(it.product((0, 1, 2), repeat=3))
AT = {t: i for i, t in enumerate(T3)}
BITS = list(it.product((0, 1), repeat=3))
TYPES = list(it.product(((1, 1), (1, -1), (-1, 1), (-1, -1)), repeat=3))     # signs of the answers to treatments 0, 1


def on_type(t, T):
    v = 1
    for signs, x in zip(t, T):
        if x:
            v *= signs[x - 1]
    return v


def rows():
    out = []
    for s in it.product((1, 2), repeat=3):
        for o in BITS:
            r = [0] * 27
            for k in BITS:
                r[AT[tuple(a * b for a, b in zip(k, s))]] = (-1) ** sum(a * b for a, b in zip(k, o))
            out.append(r)
    return out


def symmetries():
    out = []
    for p in it.permutations(range(3)):
        for swap in BITS:
            for flip in it.product((0, 1), repeat=6):
                g = []
                for t in T3:
                    u = [x if x == 0 or not swap[i] else 3 - x for i, x in enumerate(t)]
                    g.append((AT[tuple(u[p[i]] for i in range(3))], (-1) ** sum(flip[2 * i + x - 1] for i, x in enumerate(t) if x)))
                out.append(g)
    return out


def rank(M):
    M, r = [[Q(x) for x in row] for row in M], 0
    for c in range(27):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def certificates():
    R, G, seen, lines = rows(), symmetries(), set(), []
    for line in Path(__file__).with_name('three_people.jsonl').read_text().splitlines():
        c = json.loads(line)
        law, F = ([Q(x) for x in c[key].split()] for key in ('law', 'functional'))
        signed = {TYPES[int(i)]: Q(x) for i, x in c['signed'].items()}
        prob = [sum(a * x for a, x in zip(r, law)) / 8 for r in R]
        assert law[0] == 1 and min(prob) >= 0
        assert rank([r for r, x in zip(R, prob) if x == 0]) == 26
        assert [sum(m * on_type(t, T) for t, m in signed.items()) for T in T3] == law
        price = sum(map(abs, signed.values()))
        assert max(abs(sum(f * on_type(t, T) for f, T in zip(F, T3))) for t in TYPES) <= 1
        assert sum(f * x for f, x in zip(F, law)) == price
        m = lcm(*(x.denominator for x in law))
        key = tuple(int(x * m) for x in law)
        orbit = {tuple(key[i] * s for i, s in g) for g in G}
        assert not orbit & seen
        seen |= orbit
        lines.append((price, prob.count(0), len(orbit)))
    lines.sort()
    print('classes', len(lines), ' members', len(seen), ' largest price', max(lines)[0])
    return seen, lines


def main():
    if sys.argv[1:] == ['rows']:
        print(64, 27)
        for r in rows():
            print(*r)
        return
    seen, lines = certificates()
    if sys.argv[1:] == ['classes']:
        rays = {tuple(map(int, line.split(':')[1].split())) for line in sys.stdin}
        assert rays == seen
        print('extreme rays found by double description', len(rays), ' the same as the members')
        for p in sorted({p for p, _, _ in lines}):
            print('price', p, ' classes', sum(q == p for q, _, _ in lines), ' vertices', sum(n for q, _, n in lines if q == p))
        print('classes with 26 vanishing probabilities', sum(z == 26 for _, z, _ in lines))
    assert len(lines) == 46 and len(seen) == 53856 and max(lines)[0] == Q(5, 2)
    print('OK')


if __name__ == '__main__':
    main()
