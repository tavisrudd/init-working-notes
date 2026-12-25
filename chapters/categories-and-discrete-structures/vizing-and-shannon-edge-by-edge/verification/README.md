# The lemma on a triangle with slack

One lemma of the chapter, "A triangle with slack", rests on a computation. Three theorems use it and are therefore computer-assisted: "A share for each edge", "The formula with both ratios" and "Where θ is best possible". The corollary "An edge cover for each multigraph" follows from the first of them. No other statement of the chapter uses a computation. In particular the theorem "Vizing and Shannon, edge by edge" has a proof by hand.

| File                 | Content                                                    |
|----------------------|------------------------------------------------------------|
| `triangle_check.py`  | the program; its header states what is proved              |
| `triangle_check.txt` | expected output                                            |
| `runs/RUNS.json`     | command and SHA-256 hashes of the program and the output   |

Check, a few seconds:

    uv run --no-project --with sympy==1.14.0 python -B triangle_check.py

The output must equal `triangle_check.txt`. The program stops with an error if any inequality fails.

**What it proves.** Part J is the inequality of the lemma for k = 1/3 after the reductions in the text, with its cases of equality. Part K is the strict inequality for k = 2/5. The domain is divided into charts from the unit cube or square. In each chart the difference of the two sides is a monomial times p/q. All coefficients of the polynomials p and q in the Bernstein basis are nonnegative, so p and q are nonnegative on the whole cube. The zeros are the faces on which all coefficients vanish. There is no sampling, no floating-point number and no subdivision of the cube.

**What is trusted.** Python's integers and fractions, and the expansion of rational functions by SymPy. As a test, the program compares each expansion with the original function at 125 rational points.

**What it does not prove.** The reduction of the lemma to these inequalities, and that the charts cover the domain. Both are in the text.
