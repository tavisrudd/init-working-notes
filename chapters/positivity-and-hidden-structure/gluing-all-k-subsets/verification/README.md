# The largest price of all pairs of n bits, n = 3 to 9

Give each pair of n fair bits a sign: the two bits are surely equal or surely opposite. By the proposition on all pairs of n bits in the chapter, the largest price over all compatible pair laws of n bits is reached by such data. Flips and permutations of the bits do not change the price, so one representative of each switching class of signed complete graphs is enough.

`pairs_bits.json` has, for each n and each class, the pairs that are opposite and a signed joint law with rational masses (point: mass). For the classes with the largest price it also has a dual function: one coefficient for each pair and a constant.

`pairs_bits.py check` tests in exact rational arithmetic that every signed law in the file has total mass 1 and the prescribed mean of each product of two bits, written as signs. The file has masses only at points with the first bit equal to 1; the mean over the flip of all bits has the same negative mass and fair bits, so it has the prescribed pair laws. The negative mass is an upper bound for the price of the class. It also tests that each dual function has values between -1 and 0 at all points and that its value on the data is the largest of these negative masses. So this number is the largest price of the classes in the file. Points are numbered in the order of the function `pts`, with the first bit equal to 1.

`classes.py` shows that no class is missing. It computes the number of switching classes from the orbit-counting lemma and tests that the classes in the file are pairwise inequivalent. The numbers agree with the sequence A002854 of the OEIS.

Run from this directory, with the Python standard library only. Each program takes a few seconds, and its output must equal the stored file.

    python3 -B pairs_bits.py check     # pairs_bits.txt
    python3 -B classes.py              # classes.txt

`python3 pairs_bits.py make 9`, with SciPy, writes the file anew. It uses floating-point linear programmes only to find the certificates.

# Alphabet-scaling checks

`alphabet_scaling.py` uses the Python standard library only, runs deterministically in under a second, and reproduces `alphabet_scaling.txt` byte-for-byte. It checks:

- exact rational arithmetic for the uniform-marginal reduction on six skewed marginal vectors and a non-product compatible family on `(n=3, k=2, q=3)` together with a dual view-function identity;
- the uniform-alphabet Jensen--Khintchine bound by enumeration on six test tuples with numerical comparison of the two sides,
- the exact Lagrange-interpolation bounds `B_{k,d}` (nodes `j/k`) and numerical estimates of `C_2, ..., C_5` and the direct `k=2` constant,
- the exact multinomial-threshold identity over `Q^t` for eight cases (including `(n=3, q=2)` and the boundary `tau = t`) on deterministic asymmetric doubly stochastic pair laws, and numerical estimates of the regime constants. Table [4c] evaluates `2/g` in floating point, where `g` is the conditional Jensen lower bound on `gamma`. The selected `tau*` maximises the computed bound `g` over the tested integers from 1 to `min(t, floor(t/Q + 10 sqrt(t/Q + 1) + 25))`.
- the modular-sum Bernstein, Chernoff/Poisson, and constant-recovery inequalities (including the `k=2, delta=1` threshold `e^2/16`);
- exact `(k-1)`-consistency, proper-subset marginals (`1 <= s <= k-2`), and extension counts for the determinant families, the exact signed joint law proving `N(p) = 1` for `(n=4, k=3, q=3)` rainbow triples, the Turan bounds for `n = 4..9`, and exact comparison against the constant family `x_i + x_j + x_l = 1 (mod 3)`.

Run from this directory:

    python3 -B alphabet_scaling.py            # alphabet_scaling.txt
    python3 -B alphabet_scaling.py --check   # verify exact match

SHA-256 digests:

- `alphabet_scaling.py`: `fd3da32c00cb0e63635251dc3b340617161c96cf17a86a837962dc7caee34aaa`
- `alphabet_scaling.txt`: `0eba67aad2b12a831aa9653c3ef133b7d4d0aabe6e9a43afb882823a487162f6`
