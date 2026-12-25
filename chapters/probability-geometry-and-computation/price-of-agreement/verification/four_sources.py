"""Four sources, one observer for each pair of them, 36 values (standard library, exact fractions).

The square of the table "A Latin square of order 6, the digits, and 12 transversals, the letters" is typed in below. The program checks
that it is a Latin square and that every letter stands once in each row, in each column and with each digit. Then it goes through all
6*6*6*12 states of the four sources. Each observer is a table with two letters as input.
Replay: python3 -B four_sources.py        Expected output: four_sources.txt
"""
from fractions import Fraction
from itertools import combinations, product

TABLE = '''
0ab 1ce 2kl 3dh 4ij 5fg
5ci 2ab 4dg 0jk 1fh 3el
1dl 5jk 3ac 4bf 2eg 0hi
4ek 3fi 5bh 1ag 0cl 2dj
3gj 4hl 0ef 2ci 5ad 1bk
2fh 0dg 1ij 5el 3bk 4ac
'''
square = [row.split() for row in TABLE.split('\n') if row]
CELLS = list(product(range(6), repeat=2))
digit = {(r, c): int(square[r][c][0]) for r, c in CELLS}
letters = {(r, c): square[r][c][1:] for r, c in CELLS}

assert all({digit[r, c] for c in range(6)} == set(range(6)) for r in range(6))
assert all({digit[r, c] for r in range(6)} == set(range(6)) for c in range(6))
assert all(len(set(letters[k])) == 2 for k in CELLS)
for name in 'abcdefghijkl':
    where = [k for k in CELLS if name in letters[k]]
    for data in ([r for r, _ in where], [c for _, c in where], [digit[k] for k in where]):
        assert sorted(data) == list(range(6))
print('Latin square: yes. Each letter once in each row, in each column and with each digit: yes.')

sources = [range(6), range(6), range(6), 'abcdefghijkl']
fits = [lambda x, k: x == k[0], lambda x, k: x == k[1], lambda x, k: x == digit[k], lambda x, k: x in letters[k]]
observer = {}
for s, t in combinations(range(4), 2):
    for x, y in product(sources[s], sources[t]):
        cells = [k for k in CELLS if fits[s](x, k) and fits[t](y, k)]
        assert len(cells) == 1
        observer[s, t, x, y] = cells[0]
print('Any two of row, column, digit and letter determine one cell: yes.')

states = list(product(*sources))
chance = dict.fromkeys(CELLS, Fraction(0))
for state in states:
    said = {observer[s, t, state[s], state[t]] for s, t in combinations(range(4), 2)}
    if len(said) == 1:
        chance[said.pop()] += Fraction(1, len(states))
p = sum(chance.values())
assert p == Fraction(1, 36) and all(r == Fraction(1, 36 ** 2) for r in chance.values())
print(f'{len(states)} states. Chance of agreement {p}. Given agreement each of the {len(chance)} cells has probability {chance[0, 0] / p}.')
