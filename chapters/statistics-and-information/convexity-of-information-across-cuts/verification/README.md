# Examples and small cases, in exact arithmetic

All statements of the chapter are proved in the text. `examples.py` recomputes the examples and small cases of the schemes with integers and fractions. An entropy in bits is computed only for laws whose probabilities are powers of two, or as a rank.

- `parity`: the opening example. Six bits, two triples with a common parity: the pair laws of the two joint laws agree, and the information between the triples is 0, 0 and, for the equal mixture, one bit.
- `criterion`: four sites and every family of groups that does not contain the whole set. The scheme from the minimal uncovered sets has the excess +1, 0 or -1 bit on a cut with two, one or no uncovered sides.
- `shamir`: six sites with letters modulo 7 and polynomials of degree at most 2. The excess is log 7 on the ten cuts into triples and 0 on all others.
- `bits`: six bits and all fifteen partitions into three pairs, with the excess on every cut as in the proposition on six bits.
- `line6`: six signs on a line. The direction has pair sums 0, the second derivative of the price is -11516261/500000, and the marginals tested are products of functions of pairs.
- `line5`: five sites on a line. The equation is tested in 38 directions that span all free directions, by multiplicative identities between rational numbers. The third-order terms of the two marginals are not 0.

Run from this directory, with the Python standard library only. It takes about a second, and the output must equal `examples.txt`.

    python3 -B examples.py
