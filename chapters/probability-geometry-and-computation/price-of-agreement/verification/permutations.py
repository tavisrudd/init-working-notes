"""Five sources, one observer for each pair, 36 values, if two of the five families of blocks contain partitions.

These two families are taken as the rows and the columns of a 6 x 6 square. The blocks of the other three families are permutations
of 6 letters, and permutations from different families agree in exactly one place. For each family the constant function on the 36
cells is a combination of the indicators of its blocks with nonnegative coefficients. The search shows that there are no three such
families. S_i is a set of permutations that contains the family F_i.
  reduce  a block stays in S_i only if, for each j != i, the members of S_j that meet it once cover all cells;
  cone    a node dies if the constant function is not in the cone of S_i: shown by integers y_p with sum y_p > 0 and
          sum over B of y_p <= 0 for all B in S_i. The test is in integers, so rounding cannot kill a node wrongly;
  branch  a block B of S_i that fails to meet all of S_j once: either B is in F_i, and S_j, j != i, shrink to the
          blocks that meet B once, or B leaves S_i.
A node ends with a solution if nothing is left to branch on. The run is complete if and only if no line says UNDECIDED.
Up to a change of names some block of F_3 is the identity and some block of F_4 is a permutation with one fixed point. Its cycle types
are taken in order, and a type that has been excluded is not allowed again between any two families.
Controls: for order 5 the search finds a solution (the plane of order 5), and for the Latin square of the chapter and one further
family it finds the transversals.
Replay: uv run --no-project --with numpy --with scipy python permutations.py        Expected output: permutations.txt
"""
from itertools import permutations
import time
import numpy as np
from scipy.optimize import linprog

BUDGET = 300.0


class Search:
    def __init__(self, blocks, points, families=3):
        self.X = np.array(blocks, dtype=np.int64).reshape(-1, points)      # 0/1 rows
        self.points, self.k = points, families
        self.meet = (self.X @ self.X.T) == 1
        self.nodes = self.lps = 0

    def cone_fails(self, S):
        X = self.X[S]
        if not len(X) or (X.sum(0) == 0).any():
            return True
        self.lps += 1
        n = self.points
        r = linprog(-np.ones(n), A_ub=X, b_ub=np.zeros(len(X)), bounds=[(-1, 1)] * n, method='highs')
        if r.status != 0:
            return False
        for scale in (12, 5040, 10 ** 6):
            y = np.rint(r.x * scale).astype(np.int64)
            excess = max(0, int((X @ y).max()))
            y6 = 6 * y - excess if self.size == 6 else self.size * y - excess      # subtracting excess/size at each point
            if y6.sum() > 0 and (X @ y6).max() <= 0:
                return True
        return False

    def reduce(self, S):
        again = True
        while again:
            again = False
            for i, j in permutations(range(self.k), 2):
                rows = np.flatnonzero(S[i])
                if not len(rows):
                    return False
                count = self.meet[np.ix_(rows, S[j])].astype(np.int64) @ self.X[S[j]]
                keep = (count > 0).all(1)
                if not keep.all():
                    S[i] = S[i].copy(); S[i][rows[~keep]] = False; again = True
        return all(s.any() for s in S)

    def run(self, S):
        """a solution (list of masks) or None; TimeoutError if the budget ends"""
        stack = [[s.copy() for s in S]]
        while stack:
            if time.time() > self.stop:
                raise TimeoutError
            S = stack.pop()
            self.nodes += 1
            if not self.reduce(S) or any(self.cone_fails(s) for s in S):
                continue
            pick, worst = None, 0
            for i, j in permutations(range(self.k), 2):
                rows = np.flatnonzero(S[i])
                bad = (~self.meet[np.ix_(rows, S[j])]).sum(1)
                a = int(bad.argmax())
                if bad[a] > worst:
                    worst, pick = int(bad[a]), (i, rows[a])
            if pick is None:
                return S
            i, b = pick
            without = [s.copy() for s in S]; without[i][b] = False
            inside = [s.copy() if j == i else s & self.meet[b] for j, s in enumerate(S)]
            stack += [without, inside]
        return None


def cycle_type(p):
    seen, out = set(), []
    for a in range(len(p)):
        n = 0
        while a not in seen:
            seen.add(a); a = p[a]; n += 1
        if n: out.append(n)
    return tuple(sorted(out))


def report(name, got):
    print(f'{name}:', 'a solution' if got else 'none', flush=True)


def case_pp(m):
    P = list(permutations(range(m)))
    s = Search([[int(p[r] == c) for r in range(m) for c in range(m)] for p in P], m * m)
    s.size = m
    index = {p: i for i, p in enumerate(P)}
    inverse = [tuple(sorted(range(m), key=lambda a: p[a])) for p in P]
    types = [cycle_type(p) for p in P]
    one = index[tuple(range(m))]
    kinds = sorted({t for t in types if t.count(1) == 1})
    base = s.meet.copy()
    rank = np.array([kinds.index(t) if t in kinds else -1 for t in types])
    quotient = np.array([[rank[index[tuple(q[a] for a in p)]] for p in P] for q in inverse])   # rank of q^-1 p
    for level, kind in enumerate(kinds):
        s.meet = base & (quotient >= level)
        b = types.index(kind)
        t0 = time.time(); s.stop = t0 + BUDGET; s.nodes = s.lps = 0
        try:
            got = s.run([s.meet[b].copy(), s.meet[one].copy(), s.meet[one] & s.meet[b]])
        except TimeoutError:
            print(f'order {m}, cycle type {kind}: UNDECIDED'); continue
        report(f'order {m}, cycle type {kind}', got)


def planted():
    """control: rows, columns, the Latin square of the chapter and one further family"""
    P = list(permutations(range(6)))
    s = Search([[int(p[r] == c) for r in range(6) for c in range(6)] for p in P], 36, families=2)
    s.size = 6
    words = '035421 140352 214530 352104 423015 501243'.split()
    latin = np.array([''.join(map(str, p)) in words for p in P])
    t0 = time.time(); s.stop = t0 + BUDGET
    got = s.run([latin, np.ones(720, dtype=bool)])
    report('order 6, Latin square and one further family', got)


if __name__ == '__main__':
    case_pp(5)
    planted()
    case_pp(6)
