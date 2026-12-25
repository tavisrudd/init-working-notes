# Section "Holding the signal", linear pairs in exact fractions. One mode, gamma = G = Var X = 1; F is the strength of the push.
# dX = b_X dt + sqrt(2) dW, dY = b_Y dt + sqrt(2D) dB, drift matrix M, stationary covariance [[1, r], [r, 1]], r = 3/5.
# The heat of each medium is computed from the drift, E b^2/D + div b, and compared with the formulas of the section.
# Last case: a push X/2 with E[f|X] not 0 loosens the trap, and the heat 67/16 is below the bound 6.
# Replay: python3 -B holding_exact.py     (standard library, under a second)
from fractions import Fraction as Fr


def heats(M, C, g, D):
    N = (g, D)
    for i in range(2):          # Lyapunov equation M C + C M^T + 2 diag(g, D) = 0
        for j in range(2):
            s = sum(M[i][k] * C[k][j] + C[i][k] * M[j][k] for k in range(2))
            assert s + (2 * N[i] if i == j else 0) == 0
    return [sum(M[i][a] * M[i][b] * C[a][b] for a in range(2) for b in range(2)) / N[i] + M[i][i] for i in range(2)]


# linear scheme: Cov = [[1, r], [r, 1]], v = k (Y - r X), so E[v|X] = 0 and E v^2 = k^2 (1 - r^2)
g, r = Fr(1), Fr(3, 5)
c = 1 - r * r
E, rootE = r * r / c, r / Fr(4, 5)
assert rootE ** 2 == E == Fr(9, 16)
for k in (Fr(0), Fr(5, 16), Fr(15, 16), Fr(15, 8)):
    F = k * Fr(4, 5)
    for D in (Fr(1), Fr(10), Fr(1000)):
        d = g * r - k * c       # size of the stationary current
        M = [[-g - k * r, k], [d / c + D * r / c, -d * r / c - D / c]]
        hx, hy = heats(M, [[Fr(1), r], [r, Fr(1)]], g, D)
        assert hy == g * E - F * rootE + d * d / (c * D)
        assert hx == F * F / g - F * rootE
        assert hx + hy == (g * rootE - F) ** 2 / g + d * d / (c * D)
        print(f'F={F} D={D}: tracker heat {hy}, line {g*E - F*rootE}; medium of the signal {hx}; total {hx+hy}, bound {(g*rootE-F)**2/g}')

# E[v|X] != 0: v = X/2 loosens the trap. X has rate 1/2 and variance 2; F^2 = E v^2 = 1/2.
M = [[Fr(-1, 2), Fr(0)], [Fr(1), Fr(-100)]]
cxy, V = Fr(4, 201), Fr(9, 40401)
hx, hy = heats(M, [[Fr(2), cxy], [cxy, V]], Fr(1), Fr(96, 40401))
E = 1 / (1 - cxy ** 2 / (2 * V)) - 1
assert E == 8
F_rootE = Fr(2)                 # sqrt(1/2) sqrt(8)
print(f'loosened trap: E={E}, tracker heat {hy} = {float(hy)}, below E - F sqrt(E) = {E - F_rootE}')
assert hy < E - F_rootE
print('all exact checks passed')
