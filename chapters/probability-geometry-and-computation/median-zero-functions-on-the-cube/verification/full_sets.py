#!/usr/bin/env python3
"""Finite part of the lemma on full sets, 3 <= z <= 24, in exact integer arithmetic.

Z is a set of z points of the j-cube such that every direction is the direction of an edge inside Z. For W in the
j-cube let w = |W|, a = |W & Z| >= 1, b = w - a, and let e(W) be the number of edges between W and its complement.
Claim:   A e(W) / j >= 2^j a / z - w,   with A = 2^j/z + (2^z - z^2) / (z (z-2)).

With m = z-1-j, c = min(a, m+1) and E(W) the number of edges inside W, only these facts are used:
    e(W) = j w - 2 E(W),   E(W) <= H(w),
    E(W) <= min(H(a), a - c + c(c-1)) + b min(a, 2(m+1)) + H(b),
    e(W) = e(complement of W) >= j w' - 2 H(w'),  w' = 2^j - w   (used only if 2^j < 4 z^2),
where H(0) = H(1) = 0 and H(w) = max of H(u) + H(v) + u over u + v = w, 1 <= u <= v.

Domain: all z from 3 to 24, all j with log2 z <= j <= z-1, all w from 1 to 2^j, or to 2z-1 if 2^j >= 4 z^2, and all a
from 1 to min(z, w) with w - a <= 2^j - z. The text treats w >= 2z for 2^j >= 4 z^2.
The program lists the cases that these bounds leave open. The text settles them.

    python3 -B full_sets.py            prints the result (it must equal full_sets.txt)
    python3 -B full_sets.py --check    computes it again, compares it with full_sets.txt and with the two cases in the text
"""
import sys
from fractions import Fraction
from pathlib import Path

Z_MIN, Z_MAX = 3, 24
SETTLED_IN_TEXT = [(5, 4, 8, 5), (6, 4, 8, 6)]      # (z, j, w, a)

H = [0, 0]


def edges(w):
    """The number H(w)."""
    while len(H) <= w:
        n = len(H)
        H.append(max(H[u] + H[n - u] + u for u in range(1, n // 2 + 1)))
    return H[w]


def run():
    lines, open_cases, cases = [], [], 0
    for z in range(Z_MIN, Z_MAX + 1):
        for j in range(1, z):
            size = 2**j
            if size < z:
                continue
            m = z - 1 - j
            num, den = size * (z - 2) + 2**z - z * z, z * (z - 2)          # A = num / den
            large = size >= 4 * z * z
            for w in range(1, 2 * z if large else size + 1):
                rest = size - w
                other_side = 0 if large else j * rest - 2 * edges(rest)
                for a in range(1, min(z, w) + 1):
                    b = w - a
                    if b > size - z:
                        continue
                    c = min(a, m + 1)
                    inside = min(edges(w), min(edges(a), a - c + c * (c - 1)) + b * min(a, 2 * (m + 1)) + edges(b))
                    leaving = max(j * w - 2 * inside, other_side)
                    cases += 1
                    if num * leaving * z < j * den * (size * a - w * z):
                        open_cases.append((z, j, w, a))
                        need = Fraction(j * den * (size * a - w * z), num * z)
                        lines.append(f'open: z {z} j {j} w {w} a {a}, bound for e(W) {leaving}, needed {need}')
    lines.append(f'z {Z_MIN} to {Z_MAX}: {cases} cases, {len(open_cases)} open')
    return lines, open_cases


def main():
    lines, open_cases = run()
    if sys.argv[1:] == ['--check']:
        stored = Path(__file__).with_name('full_sets.txt').read_text().splitlines()
        if lines != stored or open_cases != SETTLED_IN_TEXT:
            sys.exit('check failed')
        print('all checks passed')
    elif sys.argv[1:]:
        sys.exit(__doc__)
    else:
        print('\n'.join(lines))


main()
