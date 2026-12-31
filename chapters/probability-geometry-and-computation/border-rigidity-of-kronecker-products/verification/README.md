# Verification artifacts

This directory contains the standalone Python certificate checker for the explicit finite-field monomial words and singular-value volume calculations in this chapter.

## What is checked

`verify_kronecker_dichotomy.py` (pure Python standard library, exact finite-field arithmetic over $\mathbb{F}_4 \subset \mathbb{F}_{16}$ and exact rational arithmetic over $\mathbb{Q}$) verifies:

1. The $4$-copy monomial word $P_2 \to E_{20}(1)$ and $24$-copy monomial word $P_2 \to F_{\mathbb{Z}/3} \oplus I_1$ over $\mathbb{F}_4$ (Proposition `prop:polar-certificates`, part 1).
2. The $16$-copy monomial word $(F_{\mathbb{Z}/3} \oplus I_1) \to E_{20}(1)$ and $64$-copy monomial word $(F_{\mathbb{Z}/3} \oplus I_1) \to P_2$ over $\mathbb{F}_{16}$ (Proposition `prop:polar-certificates`, part 2).
3. The narrow-band binomial mass and explicit border-rigidity exponent $2^{0.002\sqrt{k}}$ for $P_k$ over $\mathbb{F}_2$ (Remark `rem:polar-explicit-exponent`).
4. The exact $3$-copy rational identity $P_1 = D_1 H_2 D_2 H_2 D_3 H_2 D_4$ at $t = 2$ (Tomar, Theorem 5.9(b)), and convergence of $\log_2 \det(I_N + Z_n^T Z_n) / (2^n \sqrt{n})$ to $\sqrt{2/\pi} \log_2 \varphi$ for $n \in \{20, 100, 400\}$ (Proposition `prop:sv-volume-barrier`, complementing Tomar, Remark 5.6).

## Replay

```sh
python3 verify_kronecker_dichotomy.py --check
```

Expected output is recorded in `verify_kronecker_dichotomy.txt`.
