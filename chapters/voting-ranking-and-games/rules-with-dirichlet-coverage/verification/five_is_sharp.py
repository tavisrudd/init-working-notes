"""Two cuts on five intervals: sets of three and four points are perfect, sets with one point in each interval are not.
X is the union of disjoint intervals I_1,...,I_5, ordered by interval and then by position. The labels of the points of a triple,
in increasing order, depend only on the three intervals: LABELS, and 012 for every triple that is not listed.
So whether a set of four points is perfect depends only on the intervals of its points in increasing order, a nondecreasing word of
length four in 1,...,5. The program tests all 70 words. Triples are always perfect, since their three labels are different.
The program stops with an error if a check fails. Usage: python3 five_is_sharp.py   (standard library, under a second)"""
import itertools

LABELS = {'123': '012', '124': '012', '134': '012', '234': '021', '125': '102', '135': '102', '235': '012', '145': '120',
          '245': '210', '345': '210',                                                     # three different intervals
          '155': '102', '224': '021', '334': '021', '445': '120', '455': '102'}           # a repeated interval


def types(word):
    """The types of all pairs W of places in the word."""
    found = []
    for W in itertools.combinations(range(len(word)), 2):
        t = [0, 0, 0]
        for r in set(range(len(word))) - set(W):
            U = sorted(W + (r,))
            t[int(LABELS.get(''.join(word[u] for u in U), '012')[U.index(r)])] += 1
        found.append(tuple(t))
    return found


def perfect(word):
    t = types(word)
    return len(set(t)) == len(t)


assert all(sorted(v) == ['0', '1', '2'] for v in LABELS.values())
words = list(itertools.combinations_with_replacement('12345', 4))
assert len(words) == 70 and all(map(perfect, words)) and not perfect('12345')
print('sets of four points: all', len(words), 'patterns of intervals perfect; one point in each interval: not perfect')
