# Finite facts used in the proofs

`checks.py` checks in exact arithmetic:

- the squared distances of the three points with an obtuse angle for the alternating group on four letters and the Heisenberg group of order 27;
- that the function on the symmetric group S3 has the circulant matrix with first row (4, 3, 1, 0, 1, 3), and the zeros in the spectrum of the function with values 16, 3, 3, 0, 15, 7;
- the generating sets without sums, for the groups in the table and for odd cyclic groups of order 5 to 39;
- the decomposition of doubly nonnegative functions on the cyclic group of order 6, on a grid of integer values;
- the sums of cut distances on the cyclic groups of order 5 and 6;
- for three matrices of roots of unity: orthogonal rows, the order of the group, the number of solutions of 2x = 0, the sum of the function, and that the size of the matrix does not divide the order.

The proof of the theorem on finitely many groups uses the last item. The others are short calculations given in the text.

Command, standard library only, below a second: `python3 checks.py`. The output must equal `checks.txt`. `runs/RUNS.json` holds the hashes.
