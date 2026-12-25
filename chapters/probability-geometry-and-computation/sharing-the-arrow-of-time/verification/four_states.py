"""Exact checks for the section on four states and fair coins. Standard library, rational arithmetic, a second.
1 Four states, three yes/no observers: each one alone sees fair coin tosses, any two see the state and not a reversible record.
2 A driven chain with three states: each question "is it state i?" has a reversible record that is not independent in time.
With --check FILE the program compares its output with FILE."""
from fractions import Fraction as F
from itertools import combinations
import sys
import coalitions as c

X = [(a, b, a * b) for a, b in c.signs(2)]; pi = {x: F(1, 4) for x in X}
P = c.rank_one(X, pi, {x: F(x[2], 2) for x in X}, {x: x[0] for x in X}); c.check_chain(X, pi, P)
for i in range(3): assert c.independent(X, pi, P, c.part((i,)), 7, True)
c.say('1 each of three observers alone: fair coin tosses, words up to length 7')
for T in combinations(range(3), 2):
    assert len({c.part(T)(x) for x in X}) == 4; c.say('1 observers', T, 'see the state;', c.witness(X, pi, P, c.part(T), 2))
X = [0, 1, 2]; pi = {x: F(1, 3) for x in X}; P = {(i, j): (F(1, 6), F(13, 24), F(7, 24))[(j - i) % 3] for i in X for j in X}
c.check_chain(X, pi, P)
for i in X:
    box = lambda x: int(x == i)
    assert c.witness(X, pi, P, box, 7) is None and not c.independent(X, pi, P, box, 2)
c.say('2 three states: each question reversible, words up to length 7, and not independent in time'); c.say('ok')
text = '\n'.join(c.LINES) + '\n'
if len(sys.argv) == 3 and sys.argv[1] == '--check':
    if open(sys.argv[2]).read() != text: sys.exit('the output differs')
    print('same output')
else:
    print(text, end='')
