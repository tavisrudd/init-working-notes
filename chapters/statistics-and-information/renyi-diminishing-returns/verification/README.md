# Exact walk counts

`exact_walk_counts.py` checks the numbers quoted in the example on simple random walk and in the remark on symmetric steps. It uses exact integers and the Python standard library.

- Simple random walk on ℤⁿ for n from 1 to 8: the numbers of paths of one, two and three steps to each point, their power sums of order 3, 4 and 5, and the least n at which concavity fails.
- The affine groups over the fields with q elements, q an odd prime up to 97: the least q at which the law in the proof violates concavity at orders infinity and 2.
- One pair of laws on the symmetric group of degree three.

Run `python3 exact_walk_counts.py`. The output must equal `exact_walk_counts.txt`. No proof in the chapter uses these numbers.
