#!/usr/bin/env python3
"""Determined sets of 3^k - 1 types for k people with two treatments and two answers each, k = 2, ..., 7.

  python3 -B determined_sets.py            prints one line for each k; the output is runs/determined_sets.txt

A type is a word of k letters. A letter 0, 1, 2, 3 stands for the pair of answers 00, 01, 10, 11 to the treatments 0 and 1.
The first person has the most significant digit in base 4. By the lemma "Certificates" of the chapter, the zero set of a function G
on types is determined if G is visible, G >= 0, and the laws of its zeros are linearly independent.
The program builds an integer function for each k and tests this directly:
  visible       G(00) + G(11) = G(01) + G(10) in the place of every person, for all letters of the others
  nonnegative   the least value is 0
  number        there are 3^k - 1 zeros
  independence  the vectors of the 3^k products of the functions 1, answer to 0, answer to 1 have rank 3^k - 1 modulo 3.
                These products span the visible functions, and the rank modulo 3 is a lower bound for the rank.
For k = 7 it also checks that the zero set and its image under the exchange of the answers of the first person are disjoint.
How the functions were found does not matter for the proof. For k = 2 it is 2 minus the expression of Clauser, Horne, Shimony and Holt,
over 4. For k = 3 it is stored. For k + 1 the four parts with first letter 00, 01, 10, 11 are a A, c C, a A + b B - c C, b B,
where A is the last function and B, C are images of it under permutations of the letters of single people.
Standard library, integers only. The run is its own check."""
from math import gcd

K3 = '1212220000221010011202021010110022002020021300331100002212010123'
FLIP = '3210'
STEPS = {3: ((2, 2, 1), ('0123', FLIP, '0123'), ('2301', '3120', '1302')),
         4: ((5, 7, 2), ('0123',) * 3 + (FLIP,), ('3120', '2031', '0123', '0123')),
         5: ((14, 14, 5), ('0123',) * 4 + (FLIP,), ('0123', '3120', '2301', '1302', '3120')),
         6: ((27, 13, 5), ('0123',) * 5 + (FLIP,), ('1032', '0213', '1032', '3210', '1032', '1302'))}


def image(G, k, perms):                     # perms[j] acts on the letter of person k - j
    out = [0] * 4**k
    for t, x in enumerate(G):
        out[sum(int(perms[j][t >> 2 * j & 3]) << 2 * j for j in range(k))] = x
    return out


def visible(G, k):
    return all(G[t] + G[t + 3 * 4**j] == G[t + 4**j] + G[t + 2 * 4**j]
               for j in range(k) for t in range(4**k) if t >> 2 * j & 3 == 0)


def rank3(types, k):                        # vectors modulo 3 as two bit masks: places with 1, places with 2
    pivots = {}
    for t in types:
        v = 1
        for j in reversed(range(k)):        # tensor product with (1, answer to 0, answer to 1)
            z, n = t >> 2 * j & 3, v.bit_length()
            size = 3 ** (k - 1 - j)
            v = v | (v << size if z >> 1 else 0) | (v << 2 * size if z & 1 else 0)
        one, two = v, 0
        while one | two:
            h = (one | two).bit_length()
            if h not in pivots:
                pivots[h] = (one, two) if one >> h - 1 & 1 else (two, one)
                break
            p, q = pivots[h]
            if one >> h - 1 & 1:
                p, q = q, p
            zero, free = ~(one | two), ~(p | q)
            one, two = one & free | zero & p | two & q, two & free | zero & q | one & p
    return len(pivots)


def chsh():
    s = lambda bit: 1 - 2 * bit
    return [(2 - s(a >> 1) * s(b >> 1) - s(a >> 1) * s(b & 1) - s(a & 1) * s(b >> 1) + s(a & 1) * s(b & 1)) // 4
            for a in range(4) for b in range(4)]


def main():
    for k in range(2, 8):
        if k == 2:
            G = chsh()
        elif k == 3:
            G = [int(x) for x in K3]
        else:
            (a, b, c), second, third = STEPS[k - 1]
            A = [a * x for x in G]
            B = [b * x for x in image(G, k - 1, second)]
            C = [c * x for x in image(G, k - 1, third)]
            G = A + C + [x + y - z for x, y, z in zip(A, B, C)] + B
            g = gcd(*G)
            G = [x // g for x in G]
        zeros = [t for t, x in enumerate(G) if x == 0]
        rank = rank3(zeros, k)
        assert len(G) == 4**k and visible(G, k) and min(G) == 0 and len(zeros) == rank == 3**k - 1
        if k == 7:                          # exchange of both answers of the first person: letter z becomes 3 - z
            assert not {t ^ 3 << 2 * k - 2 for t in zeros} & set(zeros)
        print(f'k={k}: visible, least value 0, largest value {max(G)}, zeros {len(zeros)} = 3^{k} - 1 of {4**k} types, '
              f'rank {rank}; outcomes of one experiment {2**k}')
    print('k=7: the zero set is disjoint from its image under the exchange of the answers 0 and 1 of the first person')
    print('OK')


if __name__ == '__main__':
    main()
