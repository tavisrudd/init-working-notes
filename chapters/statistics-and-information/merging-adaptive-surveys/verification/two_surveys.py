"""Two surveys with yes/no questions, or with three answers: explicit pairs and exact certificates for their price.

python3 -B two_surveys.py           writes one line for each pair: depths, price, the two trees, a signed law
python3 -B two_surveys.py --check   reads runs/two_surveys.txt and proves each line

A tree is written as fact(subtree for answer 0,subtree for answer 1,...), and . means stop.
A signed law is a list of types with signs, each of mass 1 or -1; a type lists the answers to facts 0, 1, 2, ...
For each line the check walks every type through both trees, joins two leaves if some type reaches both, and verifies
  * the depths, and that no branch asks a fact twice;
  * primal: the signed law gives each survey one leaf with mass 1, and has the stated negative mass;
  * dual: a function on the leaves that changes by 1 along each edge has the difference 2*price+1 at these two leaves,
    so no signed law with these images has smaller negative mass;
  * no two leaves of different surveys are at a larger finite distance, so the number is the largest over all laws.
Integer arithmetic, standard library.
"""
import sys
from collections import deque
from itertools import product

OUT = 'runs/two_surveys.txt'


def ask(facts, q=2):
    return '.' if not facts else f"{facts[0]}({','.join([ask(facts[1:], q)] * q)})"


def pair(e, i=0):
    """Facts 0 (the filter x) and 1..e (y_1..y_e).  If i > 0 the leaf that joins the (i-1)-th and the i-th word of the Gray code is split."""
    M = 2 ** e
    word = lambda k: tuple((k >> (e - r) ^ k >> (e - r + 1)) & 1 for r in range(1, e + 1))     # y_1, ..., y_e
    same = lambda known: i and all(word(i)[r - 1] == v for r, v in known.items())

    def rest(todo, known, skipped):
        if todo:
            r = todo[0]
            return f"{r}({','.join(rest(todo[1:], {**known, r: v}, skipped) for v in (0, 1))})"
        return f'{skipped}(.,.)' if skipped and same(known) else '.'

    def down(r, known):                      # ask y_r; after the first yes leave out y_(r-1)
        if r == 0:
            return '.'
        yes = rest(list(range(1, r - 1)), {**known, r: 1}, r - 1 if i % 2 == 0 else 0)
        return f'{r}({down(r - 1, {**known, r: 0})},{yes})'
    no = rest(list(range(1, e)), {}, e if i % 2 else 0)
    return f'0({no},{down(e, {})})', ask(list(range(1, e + 1)))


def parse(text):
    def node(s):
        if s[0] == '.':
            return None, s[1:]
        k = s.index('(')
        fact, s, below = int(s[:k]), s[k:], []
        while s[0] in '(,':
            t, s = node(s[1:])
            below.append(t)
        assert s[0] == ')'
        return (fact, below), s[1:]
    tree, left = node(text)
    assert not left
    return tree


def shape(tree, seen=()):
    """depth, number of answers, largest fact"""
    if tree is None:
        return 0, 0, -1
    assert tree[0] not in seen
    d, q, n = zip(*(shape(t, seen + (tree[0],)) for t in tree[1]))
    return 1 + max(d), max(len(tree[1]), *q), max(tree[0], *n)


def leaf(tree, kind):
    path = ()
    while tree is not None:
        path += ((tree[0], kind[tree[0]]),)
        tree = tree[1][kind[tree[0]]]
    return path


def graph(P, R):
    q = max(shape(P)[1], shape(R)[1])
    n = max(shape(P)[2], shape(R)[2]) + 1
    near = {}
    for w in product(range(q), repeat=n):
        a, b = ('P', leaf(P, w)), ('R', leaf(R, w))
        near.setdefault(a, {})[b] = w
        near.setdefault(b, {})[a] = w
    return near


def distances(near, a):
    d, back, todo = {a: 0}, {}, deque([a])
    while todo:
        u = todo.popleft()
        for v in near[u]:
            if v not in d:
                d[v], back[v] = d[u] + 1, u
                todo.append(v)
    return d, back


def line(P, R):
    near = graph(parse(P), parse(R))
    best = (0,)
    for a in sorted(u for u in near if u[0] == 'P'):
        d, back = distances(near, a)
        far = max(((x, v) for v, x in d.items() if v[0] == 'R'))
        if far[0] > best[0]:
            best = far + (back,)
    top, v, back = best
    law = []
    while v in back:
        law.append(near[v][back[v]])
        v = back[v]
    signs = ' '.join('+-'[i % 2] + ''.join(map(str, w)) for i, w in enumerate(reversed(law)))
    D, E = shape(parse(P))[0], shape(parse(R))[0]
    return f'depths {D} {E} ; price {(top - 1) // 2} ; {P} ; {R} ; {signs}'


def check(text):
    depths, price, P, R, law = (x.strip() for x in text.split(';'))
    P, R, k = parse(P), parse(R), int(price.split()[1])
    assert [shape(P)[0], shape(R)[0]] == [int(x) for x in depths.split()[1:]]
    near = graph(P, R)
    mass, minus = {}, 0
    for item in law.split():
        s, w = 1 if item[0] == '+' else -1, tuple(map(int, item[1:]))
        minus += s < 0
        for u in (('P', leaf(P, w)), ('R', leaf(R, w))):
            mass[u] = mass.get(u, 0) + s
    ends = {u: m for u, m in mass.items() if m}
    assert minus == k and sorted((u[0], m) for u, m in ends.items()) == [('P', 1), ('R', 1)]
    a, b = sorted(ends)
    f = distances(near, a)[0]
    assert all(abs(f[u] - f[v]) == 1 for u in f for v in near[u]) and f[b] - f[a] == 2 * k + 1
    for u in near:
        if u[0] == 'P':
            assert max(distances(near, u)[0].values()) <= 2 * k + 2
            assert all(x <= 2 * k + 1 for v, x in distances(near, u)[0].items() if v[0] == 'R')
    return shape(P)[0], shape(R)[0], max(shape(P)[1], shape(R)[1]), k


def heap(q, facts):
    """three questions on every branch at most; node u asks facts[u], and -1 means stop"""
    node = lambda u: '.' if u >= len(facts) or facts[u] < 0 else f"{facts[u]}({','.join(node(q * u + 1 + c) for c in range(q))})"
    return node(0)


if __name__ == '__main__':
    if sys.argv[1:] == ['--check']:
        rows = [check(t) for t in open(OUT)]
        two = [(k, D, E) for D, E, q, k in rows if q == 2]
        assert two == [(k, k.bit_length() + 1, k.bit_length()) for k in range(1, 32)]
        assert rows[-1] == (3, 3, 3, 6) and len(rows) == 32
        print('yes/no: prices 1 to 31 at the least depths; three answers, three questions each: price 6; all certificates hold')
    else:
        for v in range(1, 32):
            e = v.bit_length()
            print(line(*pair(e, 2 ** e - 1 - v)))
        print(line(heap(3, (0, 2, 3, 3, 1, 3, 1, 2, 2, 1, 1, -1, 1)), heap(3, (1, 2, 3, 0, 0, 0, 3, 2, 0, 2, 3, 2, -1))))
