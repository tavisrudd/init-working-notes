# A network for which condition (R) fails

`condition_r.py` proves the finite facts on which the proposition "Condition (R) can fail" rests, for the network of two oscillators stated there and α = 14/9. The certificate consists of the stationary covariance M, a rational symmetric matrix Y and the vector v = (2, −1, −2, 0), all printed in the proposition. The program checks:

1. The matrices satisfy the structural constraints of the model, the pair (F, B) is controllable, and F is Hurwitz.
2. The characteristic polynomial of the Hamiltonian matrix at α, on the imaginary axis, is the stated polynomial p(ω²), and p is the square of a quadratic plus a positive definite quadratic.
3. M solves the Lyapunov equation, and X₁ = θM⁻¹θ solves its Riccati equation.
4. The Riccati expression for X at 1 − α is positive definite at Y, and the closed loop at Y is Hurwitz.
5. vᵀ(Y + αX₁)v < 0.

All checks use rational arithmetic and the Python standard library. Decimal numbers are only printed. No other statement of the chapter uses a computation.

Run from this directory. It takes less than a second. The output must equal the stored file and end with `all assertions passed`.

    python3 -B condition_r.py     # condition_r.txt

`runs/RUNS.json` records the run with the hashes of the program and the output.
