# The finite check for full sets

`full_sets.py` supports one step of one lemma, the lemma on full sets in the section "A few zeros", for 3 ≤ z ≤ 24. The theorem on z points and the corollary on the last values use that lemma. The other results of the chapter do not.

**Claim.** Let Z be a set of z points of the j-cube with an edge in every direction. For every set W of w points, a ≥ 1 of them in Z, the number e(W) of edges between W and its complement satisfies A·e(W)/j ≥ 2^j·a/z − w, where A = 2^j/z + (2^z − z²)/(z(z − 2)).

**Method.** The program does not list sets. It takes the lower bounds for e(W) that the two preceding lemmas give in terms of z, j, w and a, and tests the claim with the best of them in exact integer arithmetic.

**Domain.** All z from 3 to 24; all j with log₂ z ≤ j ≤ z − 1; all w from 1 to 2^j, or to 2z − 1 if 2^j ≥ 4z²; all a from 1 to min(z, w) with w − a ≤ 2^j − z. The text proves the claim for w ≥ 2z if 2^j ≥ 4z², and for all z ≥ 25.

**Result.** The bounds suffice in all cases but two: j = 4, w = 8 and a = z, for z = 5 and z = 6. There the bound for e(W) is 8, and 96/11 and 192/23 are needed. The text shows e(W) ≥ 10 for both.

**Commands**, run in this directory (Python 3, standard library, about a second each):

- `python3 -B full_sets.py` prints the result, which must equal `full_sets.txt`.
- `python3 -B full_sets.py --check` computes it again, compares it with `full_sets.txt`, tests that the open cases are the two in the text, and prints `all checks passed`.

The lemmas that supply the bounds are proved in the text and are not checked here.
