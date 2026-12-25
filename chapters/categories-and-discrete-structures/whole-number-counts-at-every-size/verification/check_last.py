"""Certificates for the last steps L(12) = 92 and L(13) = 373 (Theorem "How far the arithmetic reaches" of the chapter).
Usage: check_last.py make OUT   writes the certificate;   check_last.py check CERT TREE12 TREE13   checks it (seconds).
TREE12, TREE13 = the search trees certificates/one-12-93.txt and certificates/one-13-93.txt.xz.

For a sequence k_i = sum_l a_l C(l-1+i,i) (l = 1..9) the table entry on m+I points with j marked points is
   h_j = sum_l a_l C(l-1+j,j) C(m-l+I-j,I-j)     (equation "combinations" of the chapter).
If k_0..k_(I-1) are these numbers and the last entry is k_I + v, then h_j becomes h_j + (-1)^(I-j) C(I,j) v. So an even I-j gives
C(I,j) v >= -h_j and an odd I-j gives C(I,j) v <= h_j. The certificate has two values j, one of each parity, for each I: they
leave only v = 0, and at the last I no integer v at all.
The check also (a) walks both search trees with its own arithmetic and compares the complete leaves with the two sequences;
(b) shows h_j >= 0 for all j on the last number of points, which gives the lower bounds, and for 1+C(i,2) for m = 3..11.
Exact integers, standard library; no code shared with windows/ or check_windows.py."""
import sys, lzma
from math import comb, prod, factorial
sys.setrecursionlimit(10000)
A = (3, -7, 14, -22, 26, -22, 13, -5, 1)          # 1,1,3,10,31,...
B = (4, -12, 26, -40, 44, -34, 18, -6, 1)         # 1,1,3,9,25,...
CASES = [(13, B, 93, 105), (13, A, 93, 373), (12, A, 92, 92)]   # m, a, points where the chain starts, last points

def h(m, a, I, j): return sum(x * comb(l + j, j) * comb(m - 1 - l + I - j, I - j) for l, x in enumerate(a))
def seq(a, n): return tuple(sum(x * comb(l + i, i) for l, x in enumerate(a)) for i in range(n))
def low(m, a, I, j): assert (I - j) % 2 == 0 <= j <= I; return -(h(m, a, I, j) // comb(I, j))
def upp(m, a, I, j): assert (I - j) % 2 == 1 and 0 <= j <= I; return h(m, a, I, j) // comb(I, j)

def make(out):
    with open(out, 'w') as f:
        for m, a, s, e in CASES:
            for I in range(s - m + 1, e - m + 2):
                f.write(f"{m} {a[0]} {I} {max(range(I % 2, I + 1, 2), key=lambda j: low(m, a, I, j))} "
                        f"{min(range(1 - I % 2, I + 1, 2), key=lambda j: upp(m, a, I, j))}\n")

def tree(path, m, pts):
    """leaves of the certified tree; window for k_i from sum_j h_j p(j) >= 0 with p = +-prod (d-r), p >= 0 on 0..N"""
    N = pts - m; W = [comb(pts, m + l) for l in range(N + 1)]; memo = {}; leaves = []
    lines = iter((lzma.open(path, 'rt') if path.endswith('.xz') else open(path)).read().split())
    def newton(r, sg):
        if (r, sg) not in memo:
            assert len(set(r)) == len(r) <= N and all(sg * prod(d - x for x in r) >= 0 for d in range(N + 1))
            c = [1]                                # multiply by (d-x): (d-x) C(d,l) = (l+1) C(d,l+1) + (l-x) C(d,l)
            for x in r: c = [(c[l] * (l - x) if l < len(c) else 0) + (l * c[l - 1] if l else 0) for l in range(len(c) + 1)]
            assert c[-1] == factorial(len(r)); memo[r, sg] = c
        return memo[r, sg]
    def go(k):
        i = len(k)
        if i == N + 1: return leaves.append(k) if all(sum((-1) ** (l - j) * comb(l, j) * k[l] * W[l] for l in range(j, N + 1)) >= 0 for j in range(N + 1)) else None
        if i == m + 2 and set(k) == {1}: return    # Lemma first-difference: only 1,1,1,... goes on
        lo, hi = (tuple(map(int, t.split(','))) for t in next(lines).split(';')); assert len(lo) == len(hi) == i
        kw = [x * w for x, w in zip(k, W)]; den = factorial(i) * W[i]
        a = -(sum(x * y for x, y in zip(newton(lo, 1), kw)) // den); b = -sum(x * y for x, y in zip(newton(hi, -1), kw)) // den
        for v in range(a, b + 1): go(k + (v,))
    go((1, 1)); assert next(lines, None) is None
    return leaves

def check(cert, t12, t13):
    assert tree(t12, 12, 93) == []; print('m=12: no sequence other than 1,1,1,... on 93 points')
    assert sorted(tree(t13, 13, 93)) == sorted([seq(A, 81), seq(B, 81)]); print('m=13: exactly the two stated sequences on 93 points')
    rows = iter([tuple(map(int, l.split())) for l in open(cert)])
    for m, a, s, e in CASES:
        assert all(h(m, a, e - m, j) >= 0 for j in range(e - m + 1))
        for I in range(s - m + 1, e - m + 2):
            mm, a0, II, j, jj = next(rows); assert (mm, a0, II) == (m, a[0], I)
            lo, hi = low(m, a, I, j), upp(m, a, I, jj)
            if I <= e - m: assert lo == hi == 0
            else: assert lo > hi; print(f'm={m} k={seq(a, 6)}...: passes on {e} points, unique extension from {s} on; on {e + 1}: v >= {lo} (j={j}) and v <= {hi} (j={jj})')
    assert next(rows, None) is None
    for m in range(3, 12):
        I = 1 + comb(m + 1, 2) - m; assert all(h(m, (2, -2, 1), I, j) >= 0 for j in range(I + 1))
    print('1+C(i,2) passes on 1+C(m+1,2) points for m = 3..11\nok')
{'make': make, 'check': check}[sys.argv[1]](*sys.argv[2:])
