# Exact checks

`check_exact.py` uses integers and fractions only and checks:

- the worked example of the introduction: five Clifford matrices of size 8 and the vectors v1, v2, v3 give all entries of the pencil of the right triangle;
- for the shift and the clock matrix of size 3, the identity K² = 3 in the proof that the pencil on the four-ball has no dilation;
- for the quaternionic witness, the commutator identity, and the determinant at 7 × 7 integer points. Both sides are polynomials of degree at most 6 in each variable, so this proves the identity. The theorem on quaternionic size three uses it (evidence name `exact`);
- the commutator of the real witness of size four.

Only the determinant is used by a proof. The other checks repeat calculations that are written out in the text.

Command, under a second, standard library only:

- `python3 check_exact.py`; the output must equal `check_exact.txt`

`runs/RUNS.json` holds the hashes.
