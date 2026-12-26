# Verification for triangle-free Lovasz theta extremals

`verify_theta.py` uses only the Python standard library (exact integer and rational arithmetic, plus floating-point sanity checks for real upper bounds and the continuous degree-4 spectral barrier) to verify every algebraic identity, parameter check, explicit graph example, and background identity cited in the chapter.

It verifies:

1. **Polynomial identities and global bounds:** $(1+b)(2b-1)^2 = 4b^3 - 3b + 1$, the discriminant factorization $(1+\lambda(2\lambda-3)p)^2 - 4\lambda(\lambda-1)^2 p = (1-\lambda p)(1-\lambda(2\lambda-3)^2 p)$, the Bessel factorization $(1-2a)z^2+2az-1=(z-1)(1-(2\lambda-3)z)$ ($a=\lambda-1$), the identity $2L_{\mathrm{hi}}^3-3nL_{\mathrm{hi}}=n^2+n/2$ for $n=4t^3$, and the strict inequalities $\lambda_{\mathrm{hi}}>3/2$, $\lambda_{\mathrm{hi}}(2\lambda_{\mathrm{hi}}-3)^2>n$, $L_{\mathrm{hi}}^2>n/2$, and $2L_{\mathrm{hi}}^3-3nL_{\mathrm{hi}}>n^2$ for all $2\le n\le10000$.
2. **Extremal strongly regular family:** for $\mathrm{srg}(2r^2(2r+3),r(2r+1),0,r)$, exact integrality and ordering of $f=(8r^3+12r^2-2r-3)/3$ and $g=2r(r+1)(2r+1)/3$, the SRG parameter identities, strict Krein inequalities (with exact gaps $-2r(r^2-1)$ and $r^3(2r-1)$), and strict absolute bounds $2n<f(f+3)$ and $2n<g(g+3)$ for $1\le r\le1000$, printing $r=1,\dots,5$.
3. **Explicit graph realizations and non-extremal examples:** $K_2$ (both sign choices), $C_5$ (exact in $\mathbb{Q}(\sqrt{5})$), Petersen $\mathrm{srg}(10,3,0,1)$ ($r=1$) and disconnected $P\sqcup K_1$ ($n=11$), Gewirtz $\mathrm{srg}(56,10,0,2)$ ($r=2$, from an $A_6$-orbit of 56 hyperovals of $\mathrm{PG}(2,4)$), plus one-vertex sign-flip checks on Petersen and Gewirtz; Clebsch $\mathrm{srg}(16,5,0,2)$ (folded 5-cube) and Higman--Sims $\mathrm{srg}(100,22,0,6)$ (from $S(3,6,22)$ extending $\mathrm{PG}(2,4)$) showing strict inequality $\lambda_1(2\lambda_1-3)^2<n$.
4. **Degree-4 trace bounds and spectral barrier:** exact verification of $\mathrm{tr}(B^4)=2\sum_i a_i^2-\sum_{(i,j)\in\vec E} X_{ij}^4$, $a_i\le 1$, and $\mathrm{tr}(B^4)\le 2\mathrm{tr}(B^2)$ on $C_5$, Petersen, and Hoffman--Singleton $\mathrm{srg}(50,7,0,1)$, and $a_i=2$, $\mathrm{tr}(B^4)=18\le 4\mathrm{tr}(B^2)=24$ on $K_3$; numerical check of the continuous three-point degree-4 barrier spectrum at $n=100,10^4,10^8$.
5. **Attributed cubic copositive identity:** exact rational check of $S(S^2-2x^TAx)=\sum_i x_i(S-2s_i)^2+4\sum_{K_2\sqcup K_1}x_ix_jx_t-12\sum_{K_3}x_ix_jx_t$ and uniform Mantel supersaturation $12T\ge n(4e-n^2)$ on 7 graphs ($C_5$, Petersen, a non-regular 6-vertex triangle-free graph, $K_3$, $K_4$, $K_4-e$, $W_5$) across 10 deterministic integer vectors each, plus complete-bipartite zero-locus checks on $C_5$ and Petersen.

## Replay

Run from this directory (single-threaded, under 1 second, Python 3 standard library only):

```sh
python3 verify_theta.py --check
```

To regenerate `verify_theta.txt` and compare byte for byte:

```sh
python3 verify_theta.py > verify_theta.txt
python3 verify_theta.py --check
```

## SHA-256 checksums

- `verify_theta.py`: `bc5220bae308ff3a476283f839faae1845e19b3909f98235ad49075984afdda0`
- `verify_theta.txt`: `423e53fb864a19bb0ae645f086a7796194e9fe1e6c643578163ea5780623aba7`

## Trust boundary

All proofs in the chapter are analytic; none rely on this script. Items 1 (range $2\le n\le10000$) and 4 (barrier check at $n=100,10^4,10^8$) use IEEE-754 floating-point arithmetic as sanity checks alongside the exact proofs in the text; all remaining checks use exact integer or `fractions.Fraction` arithmetic.
