# Computations for this chapter

No proof uses these numbers. Everything is floating-point arithmetic unless stated.

- `disc.py`: the curve of the noise-depth inequality and the area of the slice of the disc, compared on seven points. Output `disc.txt`.
- `filter_bounds.py`: least suprema of filters for 17 choices of T, g and C. `filter_certificates.txt` holds rational primal and dual solutions of the linear programmes. `check` verifies them. The signs, sums and moments are rational, with powers rounded to 30 digits, and the supremum over the interval is bounded by the values at Chebyshev points. It then compares with the noise-depth inequality. Output `filter_bounds.txt`.
- `irreversible.py`: the two chains without reversibility. It prints the norms on mean-zero functions, the difference of the targets, and compares the laws of the paths in exact arithmetic for T up to 10. The infinite chain is cut off at age 40 T. Output `irreversible.txt`.
- `little_noise.py`: least suprema for 34 choices with noise near 1, T up to 160. `little_noise_certificates.txt` holds rational primal and dual solutions, whose noise may exceed C by at most 1e-4 (C-1). `check` verifies them and compares with the bounds of the chapter. Output `little_noise.txt`.
- `signed_burn_in.py`: a signed burn-in with noise 1.2 followed by a plain average, against exact draws, nonnegative weights and the best burn-in, on twelve two-state chains and on the 24-state chain. Errors are computed from the transition matrices. Output `signed_burn_in.txt`.
- `other_chains.py`: signed averages against the best burn-in and exact draws on a 40-state chain with three wells and on the 7-cube, for N = 10^4 and 10^6, and the N from which the bound beats exact draws. Output `other_chains.txt`.
- `short_chains.py`: signed averages against burn-in on a 24-state chain, the guarantee for g = 0.05 and M = 10, one simulation with a fixed seed, the effect of a wrong gap, and the value of the lower bound for all estimators. It takes about 50 seconds. Output `short_chains.txt`.

Run in this directory:

    python3 disc.py
    python3 filter_bounds.py check filter_certificates.txt
    python3 little_noise.py check little_noise_certificates.txt
    uv run --no-project --with numpy==2.5.5 python irreversible.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python signed_burn_in.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python other_chains.py
    uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python short_chains.py 1

Each output must equal the stored file. The certificates were made with `filter_bounds.py solve` and `little_noise.py solve`, which need numpy and scipy.
