# Computations

`gauss_certificate.py` proves the step for `k = 6` in the theorem on Conjecture 2.5 of Jonasson. It encloses `π` between two rational numbers, computes the moments of `X` as polynomials in `2/π` with rational coefficients, and bounds the mean of the polynomial `p(X)` from above, with the touching points 3/5 and 4/5. All comparisons are between rational numbers. The result is the line `k 6`: `(4^5 P_6)^2` is at least 4.375, which is above 4. The lines for the other `k` are not used in a proof.

- `python3 -I gauss_certificate.py` (standard library, one second); the output must equal `gauss_certificate.txt`

`polynomial_enclosure.py` proves the step for `k = 5` in the same theorem. The certificate `certificates/k5.json` is a polynomial with rational coefficients. The program proves in integer arithmetic that it differs from the integrand by less than 1/100000 on the whole square, computes its mean as a polynomial in `2/π`, and gets 1.99875 < 4^4 P_5 < 1.99881. Decimals in the output are rounded to the nearest digit; the comparisons with 2 and 1 are made with rational numbers. The checks are `assert` statements, so the program must not be run with `python -O`, and it refuses to.

- `python3 -I polynomial_enclosure.py check 5` (standard library, one second); the output must equal `polynomial_enclosure.txt`
- `python3 -I polynomial_enclosure.py make 5 10 1/100000` would write the certificate again; its search is in floating point and proves nothing

`check_cores.py` checks small cases in integer arithmetic with fixed seeds: the examples of the introduction; the bound and the counting identity for random skew-symmetric matrices, with and without a constraint; the bound for random zero-sum games; that circle games attain it; and the core systems of vector configurations with the numbers of violators. A last part evaluates the formula for `P_2` in floating point. No proof uses these numbers.

- `python3 -I check_cores.py` (standard library, a few seconds); the output must equal `check_cores.txt`

`runs/RUNS.json` holds the hashes.
