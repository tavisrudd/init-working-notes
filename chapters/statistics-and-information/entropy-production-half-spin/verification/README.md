# Exact Galois groups for explicit drifts

`groups.gp` works in exact arithmetic (PARI/GP). Two statements of the text rest on it.

- The proposition "Explicit drifts" uses Part 1: for each of the four matrices, with c = 1 - 2k, primes modulo which the polynomial g at c = 1/3 has the stated factorisation patterns, a prime modulo which it splits with exactly two nonsquare roots, and the comparison of the square classes of its discriminants at c = 1/3 and c = 1/5.
- The theorem "Three types" uses Part 2 (the pair of 2 × 2 matrices for the complex type) and Part 3 (the 2 × 2 quaternionic matrix), with the same data.

The primes printed are the certificate: each pattern can be checked by one factorisation modulo one prime. Part 4 and the branch point counts illustrate the theorem on observables and the proposition on branch points; no proof uses them.

Run from this directory. It takes about a second. The output must equal `groups.txt`.

    nix shell nixpkgs#pari --command gp -q groups.gp < /dev/null

`runs/RUNS.json` holds the hashes.
