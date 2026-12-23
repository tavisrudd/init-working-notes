"""Numerical illustration of the thresholds and exponents, for one true and two fitted Gaussian components on the line.

Compiles evidence.c with the C compiler `cc`, runs it for 48 data sets at each of the sizes n = 10^2, 10^6 and 10^9,
and prints a table. Prior: symmetric Dirichlet weights with parameter alpha, and means with density proportional to
|t-s|^beta on [-3,3]^2.
Columns:
  one occupied slope in log n, from n = 10^6 to 10^9, of the mean logarithm of the posterior probability that one
               component receives all observations, and its predicted value -(alpha - min(alpha, (1+beta)/2)/2);
  large        mean posterior probability that the smaller weight exceeds n^{-0.3}, at the three sizes.
Standard library only. The arithmetic is floating-point, and no proof uses the numbers.
"""
from concurrent.futures import ThreadPoolExecutor
from math import exp, expm1, lgamma, log
import os
from pathlib import Path
import subprocess
import tempfile

SIZES, SEEDS = (2, 6, 9), range(1, 49)
CASES = ((0, 0.25), (0, 1.0), (2, 0.5), (2, 1.0), (2, 2.5), (2, 4.0))
SQUARE = {0: 36.0, 2: 216.0}            # integral of |t-s|^beta over [-3,3]^2
AT_ZERO = {0: 6 / 36.0, 2: 18 / 216.0}  # marginal prior density of one mean, at 0


def run(program, size, seed):
    lines = subprocess.run([program, str(size), str(seed)], check=True, capture_output=True, text=True).stdout.split('\n')
    return float(lines[0]), [tuple(map(float, line.split())) for line in lines[1:] if line]


def posterior(alpha, beta, n, data):
    """log P(one component occupied), P(smaller weight > n^{-0.3})."""
    one, rows = data
    column = 1 if beta == 0 else 2
    step = rows[0][0] - rows[1][0]
    constant = 2 * exp(lgamma(2 * alpha) - 2 * lgamma(alpha)) / SQUARE[beta]
    masses = []
    for i, row in enumerate(rows):
        density = exp(alpha * row[0]) * (-expm1(row[0])) ** (alpha - 1) * row[column]
        masses.append(constant * density * step * (0.5 if i in (0, len(rows) - 1) else 1))
    tail = constant * exp(alpha * rows[-1][0]) * rows[-1][column] / alpha
    two, one = sum(masses) + tail, one * AT_ZERO[beta]
    empty = lgamma(2 * alpha) + lgamma(alpha + n) - lgamma(alpha) - lgamma(2 * alpha + n)
    large = sum(m for m, row in zip(masses, rows) if row[0] > -0.3 * log(n)) / two
    return log(2) + empty + log(one / two), large


def main():
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        program = str(Path(directory) / 'evidence')
        subprocess.run(['cc', '-O3', '-ffast-math', '-o', program, str(here / 'evidence.c'), '-lm'], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = {(size, seed): pool.submit(run, program, size, seed) for size in SIZES for seed in SEEDS}
            data = {key: job.result() for key, job in jobs.items()}
    print('beta alpha | one occupied predicted | large')
    for beta, alpha in CASES:
        means = {}
        for size in SIZES:
            values = [posterior(alpha, beta, 10 ** size, data[size, seed]) for seed in SEEDS]
            means[size] = [sum(column) / len(values) for column in zip(*values)]
        slope = (means[9][0] - means[6][0]) / (3 * log(10))
        price = min(alpha, (1 + beta) / 2)
        print(f'{beta:4d} {alpha:5.2f} | {slope:12.2f} {price / 2 - alpha:9.3f} | '
              + ' '.join(f'{means[size][1]:.2f}' for size in SIZES))


if __name__ == '__main__':
    main()
