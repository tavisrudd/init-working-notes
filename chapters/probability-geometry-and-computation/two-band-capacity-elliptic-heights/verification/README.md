# Verification for two-band quartic logarithmic capacity and elliptic Néron heights

`verify_capacity.py` performs every exact rational/integer check and high-precision numerical check cited in the chapter, using Python's `fractions.Fraction` and integer arithmetic together with 55-digit `mpmath` evaluation.

It verifies:

1. Exact polynomial identities in $(a_0, M)$ behind Xin's recursion ($H_2$, $K$, $\beta$, $H_3$, and the invariant $T(n) = T(n-1)$), the identity $\psi_6(P_0) = -a_0 d^9(H_2 - M^2) = -d^9\beta$, the Somos-4$(\alpha,\beta)$ recurrence and $H_n(c,d) = (-1)^n \psi_{2n+1}(P_0)/d^{n(n+1)}$ for $0 \le n \le 9$ across 11 integer pairs $(c,d)$ (plus the singular pair $(1,1)$), and strict positivity $H_n > 0$ for the five two-band pairs $(0,1)$, $(-1,1)$, $(-1,2)$, $(-3,8)$, and $(-11,8)$.
2. Exact arithmetic on `37a1` ($H_n = a_{n+2}$ for $0 \le n \le 14$ with $a_0 = a_1 = a_2 = a_3 = 1$, and $d_{2n+1} = H_n$ for $1 \le n \le 7$), `141d1` ($d_{2n+1} = H_n$ for $1 \le n \le 7$), and $(-1,2)$ ($\Delta = 784 = 2^4 \cdot 7^2$, $2P_0 = (2,0)$, $3P_0 = (-1,-2)$ smooth modulo $2$, $\psi_6(P_0) = -8192 = -2^9 \cdot 16$, singular point $(5,6) \bmod 7$, and $v_2(H_n) = \lfloor(n^2+n+1)/3\rfloor$ for $0 \le n \le 40$).
3. Exact algebraic identities and minimal-model isomorphisms $X' = 4X_m$, $Y' = 8Y_m + 4X_m$ ($u = 2$) for the two non-minimal witnesses $(-3,8)$ ($P(t) = (t^2 - 2t - 8)^2 - 64$, $H_n = 2^{n(n+1)}$ for $0 \le n \le 12$, $\Delta_{\min} = 17$ prime, exact $4$-torsion $P_0$) and $(-11,8)$ ($\Delta_{\min} = 443$ prime, $2P_0 = (3,-1)$, $X_m(3P_0) = -2/9$).
4. 55-digit `mpmath` checks of the Jacobi triple-product sign and derivative, the two-band moment integrals $s_k = \int_E t^k \frac{\sqrt{|P(t)|}}{2\pi|t|}\,dt$ ($0 \le k \le 7$) for all five integral pairs, $\log\mathrm{cap}(E) = -\log\bigl|(\omega_1/\pi)\theta_1(2v_0, q)/\theta_1'(0, q)\bigr| = \hat{\lambda}_\infty(2P_\infty)$, $\Delta = \mathrm{disc}(P)/256$, the duplication identity $\hat{\lambda}_\infty(2z_0) - 4\hat{\lambda}_\infty(z_0) = -\log|\wp'(z_0)|$, and direct gap quadrature cross-checks on all five integral pairs and on the generic real quartic $P(t) = t^4 - \frac{7}{2}t^3 - \frac{6}{5}t^2 + \frac{39}{5}t + \frac{21}{10}$ (all four base roots $t_0$).
5. Global canonical height checks across multiples $kP_0$ on `37a1` ($1 \le k \le 9$), `141d1` ($1 \le k \le 7$), $(-1,2)$ ($1 \le k \le 7$, with type-$IV$ shift $+\frac{1}{3}\log 2$), $(-3,8)$ (exact gap $\log 2$), and $(-11,8)$ ($1 \le k \le 6$ on $E_{\min}$, gap $\log 2$ to $< 10^{-48}$), plus an independent Tate doubling limit $h(X'(2^m P_0))/4^m$ ($1 \le m \le 5$) on `37a1`.
6. Self-certified exact integer Smith normal forms (checking $U M V = D$ with $|\det U| = |\det V| = 1$) across the 35-pair Somos-4 grid $c \in [-2, 2]$, $d \in [-3, 3]$ ($1 \le n \le 5$, plus the `37a1` witness $M(2, 3)$), the $b \in \{2, 3, 4\}$ sharp $\lfloor(b+1)/2\rfloor$ bound across six quadratic polynomials ($1 \le n \le 6$, including sharpness at $B(T^{-1}) = T^{-b}$), and the necessity witness $B(T^{-1}) = 1 + T^{-2}$ ($\mathrm{SNF}(M(2, 4)) = (1, 2)$).
7. Stationary Gaussian Toeplitz positivity for $(c, d) = (0, 1)$ with $L = 5$, $\gamma(0) = 11$ (exact rational Sylvester criterion on all 8 leading principal minors and 55-digit minimum eigenvalue $> 0$), together with $\sum_{j=1}^n \log\sigma_j(\Gamma(n, n)) = \log H_n - n(n - 1)\log L$ for $1 \le n \le 6$.

## Replay

Run from this directory (single-threaded, about 3 seconds, under 30 MB RAM, Python with `mpmath`):

    uv run -q --no-project --with mpmath python3 verify_capacity.py --check

The output without `--check` must match `verify_capacity.txt` byte for byte.

## SHA-256

- `verify_capacity.py`: `9f76c3deac4ed2aa8a8201b153012b63eca9f3361defd39e096ca4c1ba5ecca0`
- `verify_capacity.txt`: `5ce054421d9a9bf5b95fb689545529c209a266909863856b534562d78e9462f5`

## Trust boundary

All theorems, corollaries, and propositions in the chapter are proved analytically in the text. This script provides exact rational and integer checks (with unimodular Smith-form certificates) of finite instances and 55-digit floating-point cross-checks (not interval arithmetic) for the numerical values quoted in the examples, the generic quartic check, the valuation observation $v_2(H_n) = \lfloor(n^2+n+1)/3\rfloor$ for $0 \le n \le 40$, and the Toeplitz singular-value checks.
