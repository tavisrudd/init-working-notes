"""Exact checks of the statements of this chapter for few players: complete enumeration, integers and fractions.

Players are 0, 1, 2, ...; scores in half-points: win 2, draw 1, loss 0. A result is the number of half-points of the first player.
Given the final table, a set of results with m draws has weight nu^m, so most counts are kept for each m separately.
Every line must end with "failures 0". No proof uses this file.
Replay: python3 check_small_cases.py   (a few seconds, standard library)
"""
import itertools
from collections import defaultdict
from fractions import Fraction as Q
from math import comb

bad = 0


def say(text, tests, failures):
    global bad
    bad += failures
    print(f"{text}: tests {tests}, failures {failures}")


def rr(n):
    return list(itertools.combinations(range(n), 2))


def all_results(n, games, values):
    for r in itertools.product(values, repeat=len(games)):
        s = [0] * n
        for (a, b), x in zip(games, r):
            s[a] += x
            s[b] += 2 - x
        yield r, tuple(s), r.count(1)


def beat(w, a, b):
    return w[a, b] == 2 if a < b else w[b, a] == 0


# 1. The example with four players A, B, C, D = 0, 1, 2, 3: numbers of wins 2, 2, 1, 1.
four = [dict(zip(rr(4), r)) for r, s, m in all_results(4, rr(4), (0, 2)) if s == (4, 4, 2, 2)]
seen = sorted((beat(w, 0, 2), sum(beat(w, k, 0) != beat(w, k, 2) for k in (1, 3)), beat(w, 1, 3)) for w in four)
say("four players: A beat C, F, B beat D in the four cases", len(four),
    int(seen != [(False, 2, True), (True, 0, False), (True, 2, True), (True, 2, True)]))
odd = [r for r, s, m in all_results(4, rr(4), (0, 1, 2)) if s == (3, 2, 5, 2) and m == 1]
say("scores 3,2,5,2 with one draw: the first two players won the direct game once each", len(odd),
    int(sorted(r[0] for r in odd) != [0, 2]))

# 2. The formula without draws, with strengths kept, and the odds with their strict forms.
for n in range(2, 7):
    E = rr(n)
    d = defaultdict(lambda: [0, 0, Q(0)])
    for r, s, m in all_results(n, E, (0, 2)):
        w = dict(zip(E, r))
        split = sum(w[0, k] != w[1, k] for k in range(2, n))
        t = d[s]
        t[0] += 1
        t[1] += w[0, 1] == 2
        t[2] += Q(1, split + 1)
    f = g = 0
    for s, (c, win, inv) in d.items():
        x, y = s[0] // 2, s[1] // 2
        p = Q(win, c)
        f += p != Q(1, 2) + Q(x - y, 2) * inv / c
        if x >= y:
            a, b = min(x, n - 1 - y), min(y, n - 1 - x)
            g += b * p < a * (1 - p) or p < Q(x, x + y) or p < Q(1, 2) + Q(x - y, 2 * (n - 1))
            g += x > y and (b >= 1 and b * p == a * (1 - p) or y >= 1 and p == Q(x, x + y))
    say(f"formula and odds without draws, n = {n}", len(d), f + g)

E = rr(4)
root = (1, 2, 3, 5)  # square roots of the strengths
for nu in (Q(0), Q(1, 2)):
    P, C = defaultdict(lambda: [Q(0)] * 3), defaultdict(lambda: [Q(0)] * 3)
    for r, s, m in all_results(4, E, (0, 1, 2) if nu else (0, 2)):
        x = Q(1)
        for (a, b), v in zip(E, r):
            weight = (root[b] ** 2, nu * root[a] * root[b], root[a] ** 2)
            x *= Q(weight[v]) / sum(weight)
        P[s][r[0]] += x
        C[s][r[0]] += nu ** m
    say(f"strengths have no influence given the table, n = 4, nu = {nu}", len(P),
        sum(any(P[s][x] * sum(C[s]) != C[s][x] * sum(P[s]) for x in range(3)) for s in P))

# 3. With draws, for each number of draws: the inequality, equality at level scores, strictness for a gap of 2 or more;
#    and the identity with X/(F+1), summed over the class weights. Then frequent draws.
for n in range(2, 6):
    E = rr(n)
    d = defaultdict(lambda: [0, 0, 0])
    x_mean = defaultdict(Q)
    for r, s, m in all_results(n, E, (0, 1, 2)):
        d[s, m][r[0]] += 1
        if r[0] != 1:
            w = dict(zip(E, r))
            e = [w[0, k] - 1 for k in range(2, n) if {w[0, k], w[1, k]} == {0, 2}]
            x_mean[s, m] += Q(r[0] - 1 + sum(e), len(e) + 1)
    f = 0
    for (s, m), (lose, _, win) in d.items():
        f += win - lose != x_mean[s, m]
        gap = s[0] - s[1]
        f += gap >= 0 and win < lose or gap == 0 and win != lose or gap >= 2 and win + lose > 0 and win == lose
    say(f"direct game with draws, for each number of draws, n = {n}", len(d), f)
    for nu in (Q(2), Q(5, 2), Q(7)):
        t = defaultdict(lambda: [Q(0), Q(0)])
        for (s, m), (lose, _, win) in d.items():
            t[s][0] += lose * nu ** m
            t[s][1] += win * nu ** m
        say(f"frequent draws, n = {n}, nu = {nu}", len(t),
            sum(s[0] >= s[1] and s[1] * (s[1] - 1) * win < s[0] * (s[0] - 1) * lose for s, (lose, win) in t.items()))


# 4. Groups and rounds, for each number of draws.
def groups(n, gs, values):
    E = rr(n)
    at = {e: t for t, e in enumerate(E)}
    d = defaultdict(lambda: defaultdict(int))
    for r, s, m in all_results(n, E, values):
        o = []
        for g in gs:
            wins = {a: sum((r[at[a, b]] if a < b else 2 - r[at[b, a]]) == 2 for b in g if b != a) for a in g}
            if sorted(wins.values()) != list(range(len(g))):
                break
            o.append(tuple(sorted(g, key=lambda a: -wins[a])))
        else:
            d[s, m][tuple(o)] += 1
    f = 0
    for (s, m), W in d.items():
        follow = [o for o in itertools.product(*[itertools.permutations(g) for g in gs])
                  if all(s[g[x]] >= s[g[x + 1]] for g in o for x in range(len(g) - 1))]
        top = max(W.values())
        f += any(W.get(o, 0) != top for o in follow)
        if all(s[a] == s[b] or abs(s[a] - s[b]) >= 2 for g in gs for a in g for b in g):
            f += sum(c == top for c in W.values()) != len(follow)
    say(f"groups {gs}, n = {n}, draws {len(values) == 3}", len(d), f)


groups(4, [(0, 1), (2, 3)], (0, 1, 2))
groups(4, [(0, 1, 2)], (0, 1, 2))
groups(5, [(0, 1), (2, 3)], (0, 1, 2))
groups(5, [(0, 1, 2), (3, 4)], (0, 1, 2))
groups(6, [(0, 1), (2, 3), (4, 5)], (0, 2))
groups(6, [(0, 1, 2), (3, 4, 5)], (0, 2))


# 5. The direct match: h games 0-1, one game of each other pair.
def match(n, h, values):
    E = [(0, 1)] * h + rr(n)[1:]
    d, law = defaultdict(lambda: defaultdict(int)), defaultdict(lambda: defaultdict(int))
    for r, s, m in all_results(n, E, values):
        d[s, m][sum(r[:h]) - h] += 1
        if len(values) == 2:
            split = sum(r[h + t] != r[h + n - 2 + t] for t in range(n - 2))
            law[s, split][sum(r[:h]) // 2] += 1
    f = 0
    for (s, m), W in d.items():
        for x in range(1, h + 1):
            up, down = W.get(x, 0), W.get(-x, 0)
            f += s[0] >= s[1] and up < down or s[0] == s[1] and up != down
            f += len(values) == 2 and s[0] > s[1] and up + down > 0 and up == down
    for (s, split), W in law.items():
        T = (split + h + (s[0] - s[1]) // 2) // 2
        total = sum(W.values())
        f += any(Q(W.get(x, 0), total) != Q(comb(T, x) * comb(split + h - T, h - x), comb(split + h, h)) for x in range(h + 1))
    say(f"direct match of {h} games, n = {n}, draws {len(values) == 3}", len(d) + len(law), f)


for n, h, v in ((3, 2, (0, 2)), (4, 3, (0, 2)), (5, 2, (0, 2)), (3, 3, (0, 1, 2)), (4, 2, (0, 1, 2)), (4, 3, (0, 1, 2))):
    match(n, h, v)


# 6. Moving a point: no draws, unequal winning probabilities that do not come from strengths, two schedules.
def moves(n, games):
    p = [Q(1 + (7 * t + 3) % 10, 11) for t in range(len(games))]
    d = defaultdict(lambda: [Q(0), Q(0)])
    for r, s, m in all_results(n, games, (0, 2)):
        x = Q(1)
        for q, v in zip(p, r):
            x *= q if v else 1 - q
        d[s][0] += x
        d[s][1] += x * (r[0] == 2)
    c = f = 0
    for s in list(d):
        for up in range(n):
            for down in range(n):
                if up != down and (up == 0 or down == 1):
                    t = list(s)
                    t[up] += 2
                    t[down] -= 2
                    t = tuple(t)
                    if t in d:
                        c += 1
                        f += d[t][1] * d[s][0] < d[s][1] * d[t][0]
    say(f"moving a point, {len(games)} games of {n} players", c, f)


moves(4, rr(4))
moves(5, rr(5))
moves(4, [(0, 1), (0, 1), (0, 2), (0, 2), (0, 3), (1, 3), (2, 3), (2, 3)])
half = defaultdict(lambda: [Q(0), Q(0)])
for r, s, m in all_results(3, rr(3), (0, 1, 2)):
    half[s][0] += Q(1, 2) ** m
    half[s][1] += Q(1, 2) ** m * (r[0] == 2)
say("half a point with rare draws, nu = 1/2: 8/17 and 1/3", 2,
    sum(half[s][1] / half[s][0] != q for s, q in (((2, 2, 2), Q(8, 17)), ((3, 1, 2), Q(1, 3)))))
print("all lines together: failures", bad)
