# Exact checks

| File                 | What it checks                                                                                                   | Used by a proof                                        |
|----------------------|------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------|
| `check_holonomy.py`  | the exact elimination in the theorem on constant squared holonomy, and the formulas that lead to it              | yes, the last step of that theorem                     |
| `check_examples.py`  | constants, the examples from their minors, the inequality on random quaternionic families, the six-point spectra | no                                                     |

`check_holonomy.py` works with polynomials over the rational numbers. The domain is the range of the parameter m given in the text, with the two cases there. It prints each closure equation at the point 1 as a factorised polynomial, checks that the equations printed in the text are among the factors, and checks that all factors that were left out have no zero in the range. The final step is a count of real zeros by Sturm's theorem. The trust is in the arithmetic of sympy; there is no shorter certificate than the printed equations, which can be checked by hand.

`check_examples.py` uses integers and fractions. The random families in part C test the inequality and do not prove it. The value for fifteen points is computed from the formula, given that they are a 2-design, which is a theorem of Cohn, Kumar and Minton.

Commands, each less than a few seconds:

| Command                                                                          | Output               |
|----------------------------------------------------------------------------------|----------------------|
| `uv run --no-project --with sympy==1.14.0 python -B check_holonomy.py`           | `check_holonomy.txt` |
| `python3 -B check_examples.py`                                                   | `check_examples.txt` |

`runs/RUNS.json` holds the hashes of programs and outputs.
