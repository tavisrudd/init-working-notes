# Interval certificates for Calabi's radial equation

Two programs that share no code certify statements about the solution of V^(n−1) V′ = k^(n−1) e^(−G), G′ = V, with V′(0) = 1. Here h is the finite end point of the solution on the imaginary axis, and (H) says that V is holomorphic for |Im k| < h.

Replay these certificates from this directory. The curvature section below has its own command. It takes a few minutes and needs g++ on x86-64:

```
uv run --no-project --python 3.14 --with python-flint==0.9.0 --with numpy==2.5.5 --with scipy==1.18.1 python replay.py
```

The last line must be `ALL PASSED`. No single run needs more than 600 MB. The saved outputs in `expected/` start each run with its command. `SHA256SUMS` has the hash of every script and output.

## What each run certifies

| Evidence | Output                                            | Statement                                                               | Second program          |
|----------|---------------------------------------------------|-------------------------------------------------------------------------|-------------------------|
| loop     | `loop-ten.txt`                                    | two paths below the strip edge give different values of n log V, n = 10 | `interval-points.txt`   |
| loop     | `loop.txt`                                        | the same for all real n ≥ 11, with the limit n → ∞ included             | `interval-loop.txt`     |
| window   | `window-edge.txt`, `window-1.txt`, `window-2.txt` | (H) fails for all real n from 9.7095 to 11                              | single values of n only |
| window   | `cover-1.txt` to `cover-4.txt`                    | (H) holds at n = 9.69                                                   | none                    |
| window   | `strip-1.txt`, `strip-2.txt`                      | if (H) holds, then J < 1, for all real n from 9.69 to 9.71              | none                    |

The theorem that no multiple immerses for integers n ≥ 10 needs only the two rows marked loop. The threshold theorem needs all rows, so it rests on the first program.

## First program: `arb/`

Ball arithmetic of Arb through python-flint. Floating point (numpy, scipy) only proposes barriers, paths and step sizes. The cover, the bound near the pole and the split of the integral follow Section 5 and Appendix E of M. Caibăr, A. Loi and R. Mossa, arXiv:2612.03954. Each accepted step proves that the solution exists on a disc, by the Picard box test, and bounds the Taylor tail by Cauchy's estimates. The runs print the difference of the two values of n log V as intervals for the real and imaginary part, rounded outwards. All acceptance tests are ball comparisons, and a value that is not finite is rejected.

- `loop_certificate.py`: the paths in the variables X, ρ, λ of the chapter, in cells of e = n^(−1/2). The end point 0.30151135 is above 11^(−1/2).
- `dimension_ten.py`: lower bound for the height of the strip at n = 10, then the same paths.
- `tube_ratio.py`: enclosures of the two constants μ and θ for real n in a cell.
- `window_certificate.py`: the paths for real n in a window. Decimal end points are read as doubles. The double for 9.71 is slightly above 9.71, so `window-edge` starts at 9.7095 and covers the number 9.71 itself.
- `edge_certificate.py`: the integral J along the edge of the strip, printed as K.
- `cover_certificate.py`: a cover of the closed quarter strip at the decimal 9.69 by discs in which the solution exists. The four runs meet at −2.75, 0.75 and 1.25. The start −3.078125 is at Re k < h/100, inside the half disc about ih and the disc about 0. The bound beyond the last column is checked on a cell of doubles that contains 9.69.

## Second program: `interval/`

Interval arithmetic on doubles with the rounding mode of the processor, written for this purpose. Printed bounds are rounded outwards. `selftest.cpp` compares it with 113-bit arithmetic on random intervals. The Taylor tails are bounded by a majorant induction on sums of absolute values of coefficients, not by Picard and Cauchy.

- `cover.cpp`: all real n ≥ 11 in cells of e, in the variables (V/V(k\*) − 1)/e and kV′/(eV). The constant μ comes from backward shooting. The end point 0.3015113446 is above 11^(−1/2).
- `pointn.cpp`: one n at a time in the variables V and V′/V. The variables and the test for the Taylor tails are those of (E.2) in Appendix E of arXiv:2612.03954. It proves h > H by continuing V along the imaginary axis up to iH. A decimal n such as 9.71 is read as a neighbouring double, not always the nearest one, since the processor rounds upwards. The output prints that double. These runs do not cover an interval of n.

`pointn.cpp` starts from the Taylor series V(k)/k = Σ p_j q^j and kV′/V − 1 = Σ b_j q^j with q = −k², where

- 2j p_j = Σ_{i=1..j} b_i p_(j−i),
- (n + 2j) b_j = (2j − 1) p_(j−1) − n Σ_{i=1..j−1} b_i b_(j−i).

The following bounds are (E.1) in Appendix E of arXiv:2612.03954 with N = 0. Let ρ = (n + 4)/8. Then Σ|p_j| ρ^j ≤ 4/3 and Σ|b_j| ρ^j ≤ 1/2. Suppose this holds for the partial sums below degree N. The second equation is the coefficient of q^j in (2q d/dq + n)b = qp(1 + b) − nb², so the partial sum of |b_j| ρ^j through degree N is at most ρ(4/3)(3/2)/(n + 2) + n/(4(n + 4)) = 1/2 − n/(2(n + 2)(n + 4)) < 1/2. The first equation then bounds the partial sum of |p_j| ρ^j by 1 + (1/2)(1/2)(4/3) = 4/3. So |p_j| ≤ (4/3)ρ^(−j) and |b_j| ≤ (1/2)ρ^(−j).

## Curvature section: `curvature/`

Four further programs belong to the section on curvature. They do not touch the certificates above. Replay them from `curvature/`, in about a minute:

```
uv run --no-project --python 3.14 --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath==1.3.0 --with gmpy2==2.3.2 python replay.py
```

The last line must be `ALL PASSED`. The saved outputs are in `curvature/expected/`.

| Evidence  | Output             | What it shows                                                                         | Kind                               |
|-----------|--------------------|---------------------------------------------------------------------------------------|------------------------------------|
| curvature | `curvature.txt`    | the curvature form, the barriers, and the signs of the polynomials used in the proofs | exact symbolic algebra             |
| orders    | `orders.txt`       | the least order that fails, for all integers n from 10 to 400 and three larger ones   | certified signs in ball arithmetic |
| orders    | `orders-exact.txt` | the same at n = 12, 20, 100, 1000, by determinants and another recurrence             | exact rational arithmetic          |
| height    | `height.txt`       | the root 9.698440312633888... of Im k1(n) = h                                         | floating point, no error bound     |

The outputs `orders.txt`, `orders-exact.txt` and `height.txt` are used in no proof.

## What is trusted

The compilers and Python, Arb and python-flint for the first program, and IEEE double arithmetic with directed rounding for the second. The certificates do not check the reduction from the metric to the differential equation, which is proved in the text. The value n\* ≈ 9.698 and the positions of the branch points are floating-point values and are not certified.
