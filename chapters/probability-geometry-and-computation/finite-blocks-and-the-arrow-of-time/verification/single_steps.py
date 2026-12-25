# The switched chain on the ring of three places, steps +1, -1, 0 with probabilities 1/2, 1/5, 3/10, weight w = 4/5.
#   pair    exact fractions: the law of two successive places is met for four values of eps; both formulas for the machine
#   film    floating point: relative entropy of all words of up to ten letters, compared with the bound for films
# Replay: uv run -q --no-project --with numpy python -B single_steps.py     (a few seconds)
import math
from fractions import Fraction as Fr
import numpy as np


def ring(f, b):
    return [[1 - f - b if i == j else f if j == (i + 1) % 3 else b for j in range(3)] for i in range(3)]


def machine(e, w, f, b):
    Q = (ring(f, b), ring(b, f)); fl = (e * (1 - w), e * w)
    K = [[Q[s][x][y] * (fl[s] if s != t else 1 - fl[s]) for t in (0, 1) for y in range(3)] for s in (0, 1) for x in range(3)]
    return [w / 3] * 3 + [(1 - w) / 3] * 3, K


def pair():
    f, b, w = Fr(3, 5), Fr(1, 10), Fr(4, 5)
    for e in (Fr(1), Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
        pi, K = machine(e, w, f, b)
        assert all(sum(pi[i] * K[i][j] for i in range(6)) == pi[j] for j in range(6))
        P = [[sum(pi[3 * s + x] * K[3 * s + x][3 * t + y] for s in (0, 1) for t in (0, 1)) for y in range(3)] for x in range(3)]
        assert P == [[q / 3 for q in row] for row in ring(Fr(1, 2), Fr(1, 5))]
        J = [3, 4, 5, 0, 1, 2]
        odd = sum(float(pi[i] * K[i][j]) * math.log(K[i][j] / K[J[j]][J[i]]) for i in range(6) for j in range(6))
        even = sum(float(pi[i] * K[i][j]) * math.log(pi[i] * K[i][j] / (pi[j] * K[j][i])) for i in range(6) for j in range(6))
        dq = float(f - b) * math.log(f / b)
        formula = float(2 * w - 1) * math.log((1 - e * (1 - w)) / (1 - e * w)) + float(2 * e * w * (1 - w)) * dq
        assert abs(odd - formula) < 1e-12 and abs(even - (1 - 2 * float(e * w * (1 - w))) * dq) < 1e-12
        print(f'eps {e}: pair law exact; arrow {0.3*math.log(2.5):.5f}; sign odd: {odd:.6f}; sign even: {even:.5f}')


def film():
    for e in (.1, .01, .001):
        pi, K = machine(e, .8, .6, .1); pi, K = np.array(pi), np.array(K)
        step = [K * np.array([j % 3 == a for j in range(6)]) for a in range(3)]
        first = [pi * np.array([j % 3 == a for j in range(6)]) for a in range(3)]
        out = []
        for T in (2, 4, 6, 8, 10):
            words = {(a,): first[a] for a in range(3)}
            for _ in range(T - 1):
                words = {u + (a,): v @ step[a] for u, v in words.items() for a in range(3)}
            p = {u: v.sum() for u, v in words.items()}
            out.append(sum(q * math.log(q / p[u[::-1]]) for u, q in p.items()) / (T - 1))
        rate = .6 * math.log((1 - .2 * e) / (1 - .8 * e)) + .32 * e * .5 * math.log(6)
        assert all(T * d <= .6 * math.log(4) + T * rate + 1e-12 for T, d in zip((1, 3, 5, 7, 9), out))
        print('eps', e, 'words of 2,4,6,8,10 letters, relative entropy per step:', [round(float(x), 5) for x in out])


pair(); film()
print("all checks passed")
