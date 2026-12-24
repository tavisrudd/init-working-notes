# Exact checks for planar Ising models and resistor networks

No theorem in this chapter uses a computation. One example does, the plane rotators on a 6-cycle. The programs work in exact arithmetic, with the Python standard library only.

`check_examples.py` checks the numbers of the 4-cycle in the introduction, the two factors 7/26 and 25/96 in the example on duality, the correlation 1/3 and the conductance 3/10 of the critical regular triangle, and the determinant for the 4-cycle in the random-cluster model. The first three are computed from sums over all spin configurations, without the formulas of the chapter. The last one compares two polynomials at enough points to prove that they are equal.

`check_same_graph.py` tests the main theorem and the theorem on the same graph on random plane graphs with a fixed seed. It compares the signs of all circular minors of the inverse correlation matrix with those of a resistor network with other conductances on the same graph. It also tests the converse on matrices of Gaussian free fields. This is a test on examples and proves nothing beyond them.

`rotator_certificate.py` proves the example of plane rotators on a 6-cycle. It encloses the entries of the correlation matrix between rational numbers, with bounds for the tails of the Bessel series, and shows that one minor of size four is negative.

| Command                          | Output                    |
|----------------------------------|---------------------------|
| `python3 check_examples.py`      | `check_examples.txt`      |
| `python3 check_same_graph.py`    | `check_same_graph.txt`    |
| `python3 rotator_certificate.py` | `rotator_certificate.txt` |

Each command takes at most a few seconds. `runs/RUNS.json` holds the hashes.
