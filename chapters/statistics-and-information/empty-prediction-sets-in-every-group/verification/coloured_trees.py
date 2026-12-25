"""Two rules on coloured binary trees. Standard library only, complete enumeration.

Part 1. All ordered binary trees with m+1 leaves, m = 3, 4, 5, all choices of an active side and of a colour in 1,...,m-1 at
each inner node. A set of m leaves is an edge if it is a caterpillar whose long sides are active and whose nodes have the colours
1,...,m-1 from the top. Prints the largest number of edges among the m+1 leaves (3 is the claim).
Part 2. The same for four leaves and two colours, where three leaves are an edge if the long side of the upper node is active and
the two nodes have different colours. Prints the largest number of edges and the probability that three given leaves are an edge.
Both statements are proved in the chapter; the program is a test of them.
Replay: python3 -B coloured_trees.py     (about a second)
"""
from fractions import Fraction
from itertools import product


def shapes(leaves):
    """All ordered binary trees on the list of leaves."""
    if len(leaves) == 1:
        yield leaves[0]
        return
    for i in range(1, len(leaves)):
        for left in shapes(leaves[:i]):
            for right in shapes(leaves[i:]):
                yield (left, right)


def number_nodes(tree, counter=None):
    counter = [0] if counter is None else counter
    if not isinstance(tree, tuple):
        return tree
    k = counter[0]
    counter[0] += 1
    return (k, number_nodes(tree[0], counter), number_nodes(tree[1], counter))


def remove(tree, leaf):
    if not isinstance(tree, tuple):
        return None if tree == leaf else tree
    left, right = remove(tree[1], leaf), remove(tree[2], leaf)
    return right if left is None else left if right is None else (tree[0], left, right)


def caterpillar(tree):
    """The nodes from the top with their long sides (None at the last node), or None if the tree is not a caterpillar."""
    nodes = []
    while isinstance(tree, tuple):
        left, right = isinstance(tree[1], tuple), isinstance(tree[2], tuple)
        if left and right:
            return None
        nodes.append((tree[0], 0 if left else 1 if right else None))
        tree = tree[1] if left else tree[2]
    return nodes


for m in (3, 4, 5):
    most = 0
    for tree in map(number_nodes, shapes(list(range(m + 1)))):
        subsets = [c for c in (caterpillar(remove(tree, x)) for x in range(m + 1)) if c]
        for side in product((0, 1), repeat=m):
            active = [c for c in subsets if all(s is None or s == side[k] for k, s in c)]
            if len(active) <= most:
                continue
            for colour in product(range(1, m), repeat=m):
                most = max(most, sum([colour[k] for k, _ in c] == list(range(1, m)) for c in active))
    print(f"m={m}: at most {most} edges among {m + 1} leaves")

most = 0
for tree in map(number_nodes, shapes([0, 1, 2, 3])):
    triples = [caterpillar(remove(tree, x)) for x in range(4)]
    for side in product((0, 1), repeat=3):
        for colour in product((0, 1), repeat=3):
            most = max(most, sum(c[0][1] == side[c[0][0]] and colour[c[0][0]] != colour[c[1][0]] for c in triples))
chance = Fraction(sum(s == 0 and a != b for s, a, b in product((0, 1), repeat=3)), 8)
print(f"two colours, three leaves: at most {most} edges among 4 leaves, probability of an edge {chance}")
