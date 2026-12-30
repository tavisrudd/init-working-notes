# Verification for Conic Realizability of Centered Kernel Alignment and the Odd-Cycle Horn Hierarchy

`horn_cka_cert.py` performs deterministic floating-point checks of the explicit witnesses, identities, dual certificates, and numerical explorations cited in the chapter.

It verifies:

1. Deterministic floating-point check of the $n = 3$ one-dimensional centered representation witness achieving $F_5(L_5) = 5\sqrt{5}/4$ (Theorem `thm:five-model-horn-hierarchy`(c)).
2. Unbiased HSIC projection identity $\widehat{\mathrm{HSIC}}_1(K, L) = \frac{1}{n(n-3)}\langle \mathcal{P}_{\mathcal{Z}_n}(K), \mathcal{P}_{\mathcal{Z}_n}(L) \rangle_F$ on random Gram matrices ($n \in \{4, 5, 6, 8\}$) and explicit elliptope surjectivity witness for $\mathrm{circ}(1, -1/4, -1/4, -1/4, -1/4) \in \mathcal{E}_5 \setminus \mathcal{DNN}_5$ on $n = 5$ samples (Theorem `thm:unbiased-cka-elliptope`).
3. The four-term block-matrix sum-of-squares identity on $20$ random $C_5$-supported PSD tuples in $\mathbb{R}^6$ (Proposition `prop:c5-supported-collapse`).
4. Discrete cosine Fourier involution $\mathcal{F}_m^2 = \mathrm{id}$ and $\mathcal{F}_m(E_m) = \frac{2}{\sqrt{m}} L_m$ (including the pre-normalization scale check $|\hat e_0 - 2/\sqrt{m}| < 10^{-14}$) for $m \in \{5, 7, 9\}$ (Theorem `thm:zm-fourier-self-duality`).
5. Odd-cycle $\mathcal{DNN}_m$ primal witness $C^*$, dual certificate $S + \beta B_m$, $\mathcal{CP}_m$ path witness $C_{\mathrm{path}}$, and $2$-dimensional regular $m$-gon witness $L_m$ for $m \in \{5, 7, 9, 11\}$, confirming duality gap $< 10^{-13}$ and relative positions $0.5000, 0.5813, 0.6232, 0.6486$ (Theorem `thm:odd-cycle-dnn-exact`).
6. Multi-rank L-BFGS-B numerical checks of $F_5(C)$ over real PSD factors ($r \in \{2, 3, 4, 5, 6, 8\}$) and complex Hermitian PSD factors ($r \in \{2, 3, 4, 5\}$).

## Replay

Fast certificate check (under 1 second, no optimization):

```sh
uv run -q --no-project --with numpy python3 horn_cka_cert.py --check horn_cka_cert.txt
```

Full replay including L-BFGS-B numerical optimizations:

```sh
uv run -q --no-project --with numpy --with scipy python3 horn_cka_cert.py --run
```

## SHA-256

- `horn_cka_cert.py`: `66b90d8a8ceca36780fa138e8a0ba478dfa6eee414d6c4452350eeca6d62b11c`
- `horn_cka_cert.txt`: `c8db384ee3c083ba2e72dbc35f6c2e7fa379dceedd564ba8883845aa2b4e0343`

## Trust boundary

All theorems, propositions, and corollaries in the chapter have self-contained mathematical proofs (importing only the explicitly cited literature). The script checks the explicit witnesses, identities, and dual certificates in IEEE-754 double-precision arithmetic using NumPy, and runs fixed-seed L-BFGS-B optimizations using SciPy. No machine-checked formalization (Lean) is included.
