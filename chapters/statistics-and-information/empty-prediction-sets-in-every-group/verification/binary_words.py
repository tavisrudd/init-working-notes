"""Sets of binary words with few deletions inside the set. Standard library only, complete enumeration, exact fractions.

A set F of binary words of length m is admissible for j if every word of length m+1 has at most j positions whose deletion
leaves a word in F. The program runs through all 2^(2^m) sets F for m = 2, 3, 4 and prints, for each j, the largest share |F|/2^m
of an admissible set and the number of sets that reach it. For m = j = 3 it prints these sets.
Then it checks, for words of length 2 over three labels and j = 2, that the largest weight of an admissible set equals
max 2q(B)(1-q(B)) over sets B of labels, for all weights (a,b,c)/12 with positive integers a+b+c = 12. This second part tests
a statement that is proved in the chapter.
Replay: python3 -B binary_words.py     (a few seconds)
"""
from fractions import Fraction
from itertools import product


def deletions(labels, m):
    """The words of length m, and for each word of length m+1 the numbers of its m+1 shortened words, with repetition."""
    number = {w: i for i, w in enumerate(product(range(labels), repeat=m))}
    return list(number), [[number[c[:i] + c[i + 1:]] for i in range(m + 1)] for c in product(range(labels), repeat=m + 1)]


def worst(family, shortened):
    """The largest number of positions whose deletion leaves a word in the family (a bit mask)."""
    return max(sum(family >> i & 1 for i in s) for s in shortened)


for m in (2, 3, 4):
    words, shortened = deletions(2, m)
    best = {j: (0, []) for j in range(1, m + 1)}
    for family in range(1 << len(words)):
        size = family.bit_count()
        if all(size < best[j][0] for j in best):
            continue
        k = worst(family, shortened)
        for j in best:
            if k <= j and size >= best[j][0]:
                if size > best[j][0]:
                    best[j] = (size, [])
                best[j][1].append(family)
    for j, (size, families) in best.items():
        print(f"m={m} j={j}: largest share {Fraction(size, 2 ** m)}, sets that reach it: {len(families)}")
    if m == 3:
        for family in best[3][1]:
            print("   ", " ".join("".join(map(str, w)) for i, w in enumerate(words) if family >> i & 1))

words, shortened = deletions(3, 2)
admissible = [f for f in range(1 << len(words)) if worst(f, shortened) <= 2]
count = 0
for a in range(1, 11):
    for b in range(1, 12 - a):
        q = (a, b, 12 - a - b)
        weight = [q[x] * q[y] for x, y in words]
        largest = max(sum(v for i, v in enumerate(weight) if f >> i & 1) for f in admissible)
        assert largest == max(2 * x * (12 - x) for x in q)
        count += 1
print(f"three labels, m=j=2: {count} weights agree with max 2q(B)(1-q(B))")
