# Pieces, free systems and the mean wait of a hexad

`check_pieces.py` uses integers and arithmetic modulo a prime, except for its last line. It checks:

- all sets of six rows of the Paley matrix of order 12: a set splits into blocks of two and ten oscillators exactly if two oscillators are locked, and otherwise it is one block;
- the Steiner quadruple systems on eight labels, and for each pair of them without a common block the eight patterns in 24 oscillators of the proposition on free systems: the patterns are orthogonal, and the products have the rank that makes the system free;
- all partitions of the labels into halves, for a few numbers of patterns: orthogonality, the rank of the products, and the number of further oscillators;
- the decimals of the mean wait of a hexad, in floating point.

One proof uses the program: the proposition on free systems, item 3, for eight patterns in 24 oscillators. The rank is computed modulo the prime 2^31 - 1. This is a lower bound for the rank over the rational numbers, and it equals the upper bound given by the number of oscillators. The other checks support statements that are proved in the text.

Command, a few seconds:

- `uv run --no-project python check_pieces.py`, output `check_pieces.txt`

`runs/RUNS.json` holds the hashes.
