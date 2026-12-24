# Checks for Hardy's inequality in the light cone

No theorem of the chapter rests on these programs.

`identities.py` checks identities symbolically with SymPy: the wave operator in the coordinates outside the light cone, for dimensions 3 to 7 and degrees 0 to 3; the two functions of the example, in dimensions 3 and 4; the two formulas for the squared symbols, for rank up to 4; the ground state on hyperbolic space, for dimensions 2 to 7; and the factorisation of the Pöschl–Teller operator.

Run `uv run --no-project --python 3.14 --with sympy==1.14.0 python identities.py`. The output must equal `identities.txt`. It takes a few seconds.

`quotients.py` computes the quotient of the two integrals for explicit functions, as finite sums of Beta and Gamma values with 60 digits, using mpmath. It covers the light cone in dimensions 2, 3 and 4, with and without power weights, the exponent 4 in dimensions 3 and 4, and 2×2 positive definite matrices written in their entries. It asserts that every quotient is above the constant of the chapter. For the families with a parameter ε the quotients approach the constant as ε tends to 0. The span of functions used for matrices in part C does not come near the limit; the limit is tested in dimension 3 of part A, which is the same cone and operator in other coordinates. The random parameters in part D have a fixed seed.

Run `uv run --no-project --python 3.14 --with mpmath==1.4.1 python quotients.py`. The output must equal `quotients.txt`. It takes a few seconds.
