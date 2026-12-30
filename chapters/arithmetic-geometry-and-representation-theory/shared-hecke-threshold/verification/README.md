# Directed quartic certificate

In “A Shared Threshold for Hecke Eigenvalues in Short Prime Intervals”, the directed comparison lemma uses a finite sign check. The certificate consists of the four subdivision trees in the proof, in region order. The code and the four-line ASCII file with LF endings belong to the same chapter revision.

From the chapter’s verification directory run

    sha256sum -c SHA256SUMS
    python3 verify_quartic.py | cmp - quartic.txt
    python3 verify_quartic.py --check

The checksum command checks the two files. The middle command succeeds silently when the generated certificate agrees byte for byte. The last command compares the second calculation with the stored certificate and prints the four trees on success. The script uses only the Python standard library, tested with CPython 3.13.18. It needs no external input, randomness or network access and runs on one core in under a minute.

The inputs are the displayed quartic, the four cones in the nonnegative quadrant and their corresponding homogeneous residuals. A dot ends a branch. Each parenthesis encloses four children in the stated midpoint order. At a node test all 15 nondecreasing selections of four generators from three, with repetition. This suffices by symmetry in the four slots. Stop when every coefficient is nonnegative. A failed node at depth seven raises an error, so termination by a depth limit cannot certify a missing sign. The four trees have 67 leaves and hence 1005 final sign checks.

The default calculation evaluates 16 subset sums for each coefficient. The second calculation expands a separate monomial list over all 24 slot permutations and compares the reconstructed trees with the certificate. Both use exact integers and share the generators, subdivision and stopping rule. Replay checks the signs for the encoded polynomials. The identification of the regions and polynomials with the comparison, and its application to the prime averages, are mathematical steps in the chapter. The certificate gives no optimality result.
