#!/usr/bin/env python3
"""Small cases for the chapter on yes/no questions and the arrow of time. No proof uses this program.

All probabilities are exact fractions. Only the relative entropies of part 4 are floating point, printed to three decimals.
For a stationary chain with n states two records are equal in law if their words of length 2n-1 are; the length used is printed.

1. Two tosses of a biased coin, and two rolls of a die with three sides of unequal weights: every yes/no question gives
   equal probabilities to each word and its reversal. Three answers about two tosses do not.
2. Three tosses of a fair coin: the question of the introduction, and the number of questions that show time.
3. Steps 1, 2, 4 on Z/7 and the uniform ring with four places: no yes/no question shows time.
4. The ring with six places, S = {0,2,5}, six different probabilities: the word 0011 is shown from place 3 only, and
   sigma*T - D_T stays bounded.
5. Even n from 6 to 60: the two lemmas on walkers, by a search over pairs of places and lifted differences.

Usage: python3 -B yes_no_questions.py [--check FILE]     Python standard library, a few seconds."""
import argparse
from fractions import Fraction as Q
from itertools import product
from math import log
from pathlib import Path
import sys


def words(P, pi, box, length):
    """Yield, for each length from 2 on, the probabilities of the words of box labels."""
    n = len(pi)
    steps = [[(j, P[i][j]) for j in range(n) if P[i][j]] for i in range(n)]
    law = {(b,): {i: pi[i] for i in range(n) if box[i] == b} for b in set(box)}
    for _ in range(length - 1):
        new = {}
        for w, v in law.items():
            for i, x in v.items():
                for j, p in steps[i]:
                    d = new.setdefault(w + (box[j],), {})
                    d[j] = d.get(j, 0) + x * p
        law = new
        yield {w: sum(v.values()) for w, v in law.items()}


def gap(P, pi, box, length):
    """Largest difference between the probabilities of a word and its reversal, up to this length."""
    return max(abs(x - q.get(w[::-1], 0)) for q in words(P, pi, box, length) for w, x in q.items())


def questions(n):
    """All sets of states except the trivial ones, one of each complementary pair."""
    for code in range(1, 2 ** (n - 1)):
        yield [code >> i & 1 for i in range(n)]


def driven(P, pi):
    n = len(pi)
    assert all(sum(row) == 1 for row in P)
    assert all(sum(pi[i] * P[i][j] for i in range(n)) == pi[j] for j in range(n))
    return any(pi[i] * P[i][j] != pi[j] * P[j][i] for i in range(n) for j in range(n))


def tosses(weights, m):
    """The chain of the last m results, oldest first."""
    states = list(product(range(len(weights)), repeat=m))
    P = [[weights[t[-1]] if s[1:] == t[:-1] else Q(0) for t in states] for s in states]
    pi = []
    for s in states:
        x = Q(1)
        for c in s:
            x *= weights[c]
        pi.append(x)
    return states, P, pi


def part1():
    for name, weights, length in (('coin 1/3, 2/3', [Q(1, 3), Q(2, 3)], 7), ('die 1/7, 2/7, 4/7', [Q(1, 7), Q(2, 7), Q(4, 7)], 7)):
        states, P, pi = tosses(weights, 2)
        assert driven(P, pi)
        gaps = [gap(P, pi, s, length) for s in questions(len(states))]
        assert not any(gaps)
        yield f'1. two results, {name}: driven, {len(gaps)} yes/no questions, words up to {length}: all reversals equal'
    states, P, pi = tosses([Q(1, 2)] * 2, 2)
    box = [{(0, 0): 'A', (1, 0): 'B'}.get(s, 'C') for s in states]          # 1 is heads
    q = next(words(P, pi, box, 2))
    assert q['B', 'A'] == Q(1, 8) and ('A', 'B') not in q
    yield f'   three answers, fair coin: P(BA) = {q["B", "A"]}, P(AB) = 0'


def part2():
    states, P, pi = tosses([Q(1, 2)] * 2, 3)
    box = [int(s in ((0, 1, 1), (1, 0, 1))) for s in states]
    q = list(words(P, pi, box, 4))[-1]
    x, y = q[0, 0, 1, 0], q[0, 1, 0, 0]
    assert (x, y) == (Q(6, 64), Q(5, 64))
    seen = sum(gap(P, pi, s, 9) > 0 for s in questions(8))
    yield f'2. three tosses, fair coin: P(0010) = {64 * x}/64, P(0100) = {64 * y}/64; {seen} of 127 questions show time in words up to 9'


def part3():
    P = [[Q(1, 3) if (j - i) % 7 in (1, 2, 4) else Q(0) for j in range(7)] for i in range(7)]
    assert driven(P, [Q(1, 7)] * 7) and not any(gap(P, [Q(1, 7)] * 7, s, 7) for s in questions(7))
    yield '3. steps 1, 2, 4 on Z/7: driven, 63 questions, words up to 7: all reversals equal'
    P = [[{1: Q(7, 10), 3: Q(3, 10)}.get((j - i) % 4, Q(0)) for j in range(4)] for i in range(4)]
    assert driven(P, [Q(1, 4)] * 4) and not any(gap(P, [Q(1, 4)] * 4, s, 7) for s in questions(4))
    yield '   uniform ring with 4 places, 7/10 up: driven, 7 questions, words up to 7: all reversals equal'


def part4():
    n, b, p = 6, [1, 0, 1, 0, 0, 1], [Q(x, 10) for x in (7, 4, 8, 6, 3, 9)]
    # Stationary law with net flow 1 at each link: pi_(x+1) = (pi_x p_x - 1)/(1 - p_(x+1)), linear in pi_0; then normalise.
    line = [(Q(1), Q(0))]
    for x in range(n):
        a, c = line[-1]
        line.append((a * p[x] / (1 - p[(x + 1) % n]), (c * p[x] - 1) / (1 - p[(x + 1) % n])))
    start = -line[n][1] / (line[n][0] - 1)
    pi = [start * a + c for a, c in line[:n]]
    pi = [x / sum(pi) for x in pi]
    assert min(pi) > 0
    P = [[p[i] if (j - i) % n == 1 else 1 - p[i] if (i - j) % n == 1 else Q(0) for j in range(n)] for i in range(n)]
    assert driven(P, pi)
    sigma = sum(float(pi[i] * P[i][j]) * log(pi[i] * P[i][j] / (pi[j] * P[j][i])) for i in range(n) for j in range(n) if P[i][j])
    for w in product((0, 1), repeat=9):
        for t in range(6):
            if w[t:t + 4] == (0, 0, 1, 1):
                paths = [(x,) for x in range(n) if b[x] == w[0]]
                for c in w[1:]:
                    paths = [q + (y,) for q in paths for y in ((q[-1] + 1) % n, (q[-1] - 1) % n) if b[y] == c]
                assert {q[t] for q in paths} <= {3}
    yield f'4. ring with 6 places, unequal probabilities: 0011 is shown from place 3 only; sigma = {sigma:.3f} nats per step'
    # Floating point from here on.
    P, pi = [[float(x) for x in row] for row in P], [float(x) for x in pi]
    lost = {}
    for T, q in enumerate(words(P, pi, b, 15), 1):
        D = sum(x * log(x / q[w[::-1]]) for w, x in q.items())
        lost[T] = sigma * T - D
        assert 0.1 < lost[T] < 0.3
    yield '   sigma*T - D_T: ' + ', '.join(f'{lost[T]:.3f} (T={T})' for T in (2, 5, 8, 11, 14))


def part5():
    for n in range(6, 61, 2):
        m = 2 if n % 4 == 2 else 3
        b = [1, 0] * m
        while len(b) < n:
            b.append(1 - b[-2])
        seen = {(x, 0) for x in range(n)}          # place of the first walker, lifted difference
        todo, largest = list(seen), 0
        while todo:
            x, h = todo.pop()
            largest = max(largest, abs(h))
            assert largest <= 4
            for e, f in product((1, -1), repeat=2):
                y = ((x + e) % n, h + f - e)
                if b[y[0]] == b[(y[0] + y[1]) % n] and y not in seen:
                    seen.add(y)
                    todo.append(y)
        r = (n - 2 * m + 2) // 2
        w, starts = [0, 0, 1, 1] * (r // 2), []
        for x in range(n):
            places = {x} if b[x] == w[0] else set()
            for c in w[1:]:
                places = {(y + e) % n for y in places for e in (1, -1) if b[(y + e) % n] == c}
            if places:
                starts.append(x)
        assert starts == [2 * m - 1]
    yield '5. even n from 6 to 60: lifted differences at most 4, the word (0011)^(r/2) is shown from place 2m-1 only'


def report():
    return '\n'.join(line for part in (part1, part2, part3, part4, part5) for line in part()) + '\nall tests passed: OK\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', metavar='FILE')
    stored = parser.parse_args().check
    text = report()
    if stored is None:
        sys.stdout.write(text)
    elif Path(stored).read_text() != text:
        sys.exit('the stored output differs')
    else:
        print('the stored output is reproduced: OK')
