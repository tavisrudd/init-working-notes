"""Posterior law of the number of occupied components at finite sample sizes, for one true and two fitted components.

Compiles evidence.c with the C compiler `cc`, runs it for 32 simulated data sets at each of the sizes n = 10^2, 10^4,
10^6 and 10^9, and prints a table. Truth N(0,1). Model: two components with variance 1, independent means uniform on
[-3,3], symmetric Dirichlet weights with parameter alpha.
Rows, each with its limit for n -> infinity in the last column:
  P(one), alpha = 1/n               posterior probability that one component receives all observations,
  P(one), alpha = c / log n         for c = 1/2, 1 and 2,
  P(one), alpha uniform on (0,1),
  P(one), alpha = 1,
  median exponent, alpha = 1/2      posterior median of -2 log(a) / log n for the smaller weight a.
Entries are means over the data sets, with the standard error in brackets.
Standard library only. The arithmetic is floating-point, and no proof uses the numbers.
"""
from concurrent.futures import ThreadPoolExecutor
from math import exp, expm1, lgamma, log, sqrt
import os
from pathlib import Path
import subprocess
import tempfile

SIZES, SEEDS = (2, 4, 6, 9), range(1, 33)
ALPHAS = 100                             # midpoint rule for the uniform prior on (0,1)


def run(program, size, seed):
    lines = subprocess.run([program, str(size), str(seed)], check=True, capture_output=True, text=True).stdout.split('\n')
    return float(lines[0]), [tuple(map(float, line.split())) for line in lines[1:] if line]


def cells(alpha, rows):
    """Evidence of the cells of the grid in the logarithm of the smaller weight, and of all weights below the grid."""
    step = rows[0][0] - rows[1][0]
    constant = 2 * exp(lgamma(2 * alpha) - 2 * lgamma(alpha)) / 36
    masses = [constant * exp(alpha * row[0]) * (-expm1(row[0])) ** (alpha - 1) * row[1] * step
              * (0.5 if i in (0, len(rows) - 1) else 1) for i, row in enumerate(rows)]
    return masses, constant * exp(alpha * rows[-1][0]) * rows[-1][1] / alpha


def evidence(alpha, n, data):
    """Evidence of the event that one component receives all observations, and of the model."""
    masses, tail = cells(alpha, data[1])
    everything = lgamma(2 * alpha) + lgamma(alpha + n) - lgamma(alpha) - lgamma(2 * alpha + n)
    return 2 * exp(everything) * data[0] / 6, sum(masses) + tail


def probability(alphas, n, data):
    pairs = [evidence(alpha, n, data) for alpha in alphas]
    return sum(one for one, _ in pairs) / sum(both for _, both in pairs)


def median_exponent(alpha, n, data):
    masses, tail = cells(alpha, data[1])
    half, total = (sum(masses) + tail) / 2, 0
    for row, mass in zip(data[1], masses):
        if total + mass >= half:
            step = data[1][0][0] - data[1][1][0]
            start = row[0] + (step / 2 if total else 0)
            width = step if total else step / 2
            return -2 * (start - width * (half - total) / mass) / log(n)
        total += mass
    raise ValueError('the median lies below the grid')


def main():
    here = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as directory:
        program = str(Path(directory) / 'evidence')
        subprocess.run(['cc', '-O3', '-ffast-math', '-o', program, str(here / 'evidence.c'), '-lm'], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = {(size, seed): pool.submit(run, program, size, seed) for size in SIZES for seed in SEEDS}
            data = {key: job.result() for key, job in jobs.items()}
    uniform = [(i + 0.5) / ALPHAS for i in range(ALPHAS)]
    rows = [('P(one), alpha = 1/n', lambda n, d: probability([1 / n], n, d), 1)]
    for c in (0.5, 1, 2):
        rows.append((f'P(one), alpha = {c:g}/log n', lambda n, d, c=c: probability([c / log(n)], n, d), exp(-c / 2)))
    rows += [('P(one), alpha uniform', lambda n, d: probability(uniform, n, d), 0.5),
             ('P(one), alpha = 1', lambda n, d: probability([1.0], n, d), 0),
             ('median exponent, alpha = 1/2', lambda n, d: median_exponent(0.5, n, d), 0.5)]
    print(f'{"":30s}' + ''.join(f'{"n = 10^" + str(size):>12s}' for size in SIZES) + '   limit')
    for name, function, limit in rows:
        line = f'{name:30s}'
        for size in SIZES:
            values = [function(10 ** size, data[size, seed]) for seed in SEEDS]
            mean = sum(values) / len(values)
            error = sqrt(sum((v - mean) ** 2 for v in values) / (len(values) - 1) / len(values))
            line += f'{mean:7.2f}({error:.2f})'.rjust(12)
        print(line + f'{limit:8.2f}')


if __name__ == '__main__':
    main()
