# Exact checks for small graphs

No proof in the chapter uses a computation. `signs.py` confirms two theorems on small graphs and gives explicit models for the binary table. It needs only the Python standard library and works with integers and rational numbers.

| Command                                | Result                                    | Time       |
|----------------------------------------|-------------------------------------------|------------|
| `python3 -I signs.py`                  | must equal `signs.txt`                    | 15 seconds |
| `python3 -I signs.py --check signs.txt` | tests the printed pairs of points again   | 1 second   |

**Gaussian part.** Unit noises. The program takes all directed acyclic graphs on 3, 4 and 5 vertices whose edges go from smaller to larger labels, and the alternating 6-cycle, with all sign patterns up to changing the signs of variables. The numerator of each partial covariance is an integer polynomial in the coefficients. There are two certificates:

- *One sign.* All monomials have the same sign on the orthant, so the partial covariance is never zero there.
- *Two signs.* Two integer points of the orthant at which the numerator has opposite signs.

They confirm the theorem "What signs guarantee up to order m", with its finer claim about ancestors, and "When signs protect every arrow". Graphs with at most five vertices have least order 0 or 1 when they have a cycle; the 6-cycle has least order 1 or 2. The pairs of points are printed for graphs with at most four vertices. The check computes the partial covariances again from the precision matrix.

**Binary part.** One explicit model with rational probabilities for each number of colliders k ≤ 4 and each product of signs that allows a hidden independence. The joint law is computed exactly, and independence is tested at every value of the conditioning variables. The statement that there are no other hidden independences is proved in the text and not checked here.

`runs/RUNS.json` records the command and the SHA-256 hashes of the program and the output.
