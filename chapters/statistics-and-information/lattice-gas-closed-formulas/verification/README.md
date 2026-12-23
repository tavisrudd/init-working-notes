# Computed numbers of complex solutions

Two programs compute the number of complex solutions on small graphs by methods that the proofs do not use. They are checks. No proof in the chapter uses them.

| Evidence         | Script         | Output          | What is computed                                                                                                                                                                       |
|------------------|----------------|-----------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| hard-core-counts | `hard_core.py` | `hard_core.txt` | hard-core gases on all connected graphs with 1 to 5 vertices and on the ring with 6; all proper subsets of 2 to 5 points                                                               |
| ising-counts     | `ising.py`     | `ising.txt`     | the inverse Ising problem on all connected graphs with 2 to 5 vertices, on the ring with 6 and on two vertices joined to four others; the solutions for each acyclic orientation in the limit of strong coupling |

Run from this directory:

```
uv run --no-project --with networkx==3.6.1 --with numpy==2.5.5 python hard_core.py
nix shell nixpkgs#singular --command uv run --no-project --with networkx==3.6.1 python ising.py
```

The outputs must equal the text files. The first program takes some seconds, the second about two minutes. `ising.txt` was made with Singular 4.4.1. `SHA256SUMS` has the hash of each script and output.

What the numbers mean:

- `hard_core.py` counts points over finite fields and evaluates an interpolated polynomial at q = 1. That the count is a polynomial in q is tested at one to six further primes and is not proved.
- `ising.py` counts solutions modulo the prime 1000003 at pseudorandom couplings and densities with a fixed seed, with two data sets for each number. The number at generic complex data could differ.

Each program compares its numbers with the theorems and prints the number of exceptions, which is 0 in every line.
