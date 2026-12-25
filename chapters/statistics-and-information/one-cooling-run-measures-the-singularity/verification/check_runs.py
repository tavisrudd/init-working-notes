"""Checks the recorded simulations and the closed formulas of the chapter. Standard library only, about a second.

  check_runs.py formulas    the rate at a corner with two exponents in four forms: a double integral by quadrature, the ratio
                            R(l)R(m)/R(l+m), the form with hidden weights, and Selberg's integral; and the factor 4 paid for an
                            unknown multiplicity
  check_runs.py paths       runs/path-*.txt against the theorems on one cooling path
  check_runs.py corners     runs/corners.txt against the theorems on corners

A simulation proves nothing. The tests ask only that the recorded means agree with the formulas within 4.5 standard errors, or,
where the theorem is a limit, that they lie as close to it as stated in the line that is printed.
"""
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
R = lambda x: math.gamma(x + .5) / (math.sqrt(math.pi) * math.gamma(x))
B = lambda x, y: math.gamma(x) * math.gamma(y) / math.gamma(x + y)
bad = 0


def test(ok, text):
    global bad
    bad += not ok
    print('ok ' if ok else 'BAD', text)


def beta_cdf(l, m, n=40000):
    """Distribution function of the Beta law on the grid x = sin(pi i/(2n))^2, by the midpoint rule in the angle."""
    h, total, out = math.pi / (2 * n), 0., [0.]
    for i in range(n):
        a = (i + .5) * h
        total += math.sin(a) ** (2 * l - 1) * math.cos(a) ** (2 * m - 1)
        out.append(total)
    return h, [x / total for x in out]


def formulas():
    selberg = lambda a, b: math.prod(math.gamma(a + j / 2) * math.gamma(b + j / 2) * math.gamma(1 + (j + 1) / 2)
                                     / (math.gamma(a + b + (1 + j) / 2) * math.gamma(1.5)) for j in (0, 1))
    for l, m in ((1, 1), (.5, .5), (.5, 1), (1.7, .6), (2, 3)):
        s = l + m
        h, c = beta_cdf(l, m)
        # (s/2) E|X-X'| = s int c(1-c) dx, x = sin(a)^2, trapezoidal rule in a
        double = s * h * sum(p * (1 - p) * math.sin(2 * i * h) for i, p in enumerate(c))
        ratio = R(l) * R(m) / R(s)
        hidden = R(s + .5) * B(l + .5, m + .5) / B(l, m)
        square = s / 2 * selberg(l, m) / B(l, m) ** 2
        gap = max(abs(x / ratio - 1) for x in (hidden, square))
        test(gap < 1e-12 and abs(double / ratio - 1) < 1e-4,
             f'exponents {l}, {m}: quadrature {double:.6f}, ratio {ratio:.6f}, hidden weights {hidden:.6f}, Selberg {square:.6f}')
    # x on (0,1) has variance 1/12; log x has mean -1 and variance 1, and covariance 1/4 with x
    test(abs((1 / 12 - 1 / 16) - 1 / 48) < 1e-15, 'x has squared distance 1/12 from the constants and 1/48 from the span of 1 and log x')


def number(pattern, text):
    return float(re.search(pattern, text)[1])


def paths():
    for name, lam, t in (('one-120', 1, 120), ('one-500', 1, 500), ('half-120', .5, 120), ('half-500', .5, 500)):
        x = (HERE / f'runs/path-{name}.txt').read_text()
        reps = number(r'reps (\d+)', x)
        winners, rate = number(r'E\|W\| ([\d.]+)', x), number(r'mean/T ([\d.]+)', x)
        score = re.search(r'nu\(D\): mean (-?[\d.]+) \(s\.e\. ([\d.]+)\), variance ([\d.]+)', x)
        energy = re.search(r'Z\(t\): mean (-?[\d.]+) \(s\.e\. ([\d.]+)\), variance ([\d.]+)', x)
        fit = number(r'paths with right m: .*?variance ([\d.]+)', x)
        right, cut = number(r'right m: ([\d.]+)', x), 12 / R(lam) / (1 - t ** -.5) ** 3
        test(abs(rate - R(lam)) < 2 / t + .02, f'lambda {lam}, log t {t}: changes per unit of log t {rate:.4f}, limit {R(lam):.4f}')
        test(abs(float(score[1])) < 4.5 * float(score[2]) and abs(float(score[3]) / winners - 1) < 4.5 * math.sqrt(2.2 / reps),
             f'  score: mean {score[1]}, variance {score[3]}, mean number of winners {winners:.2f}')
        test(abs(float(energy[1])) < 4.5 * float(energy[2]) and float(energy[3]) < math.pi ** 2 / 3 * (1 + 4.5 * math.sqrt(3.3 / reps)),
             f'  integral of the energies: error {energy[1]}, variance {energy[3]}, bound {math.pi ** 2 / 3:.4f}')
        test(abs(fit / cut - 1) < 4.5 * math.sqrt(2.3 / (reps * right)) + .03,
             f'  right multiplicity {100 * right:.1f} percent; (log t)^3 variance of the exponent {fit:.2f}, '
             f'with the cut {cut:.2f}, limit {12 / R(lam):.2f}')


def corners():
    x = (HERE / 'runs/corners.txt').read_text()
    for block, (l, m, logs) in zip(re.split(r'(?m)^A\. ', x)[1:], ((.5, 1, 0), (.5, 1, 1), (1, 1, 0), (1.5, .5, 0)), strict=True):
        want = (1 / l + 1 / m) * R(l) * R(m) / R(l + m)
        slope, error = map(float, re.search(r'N=1e12 .*slope ([\d.]+) \+- ([\d.]+)', block).groups())
        rate, se = map(float, re.search(r'per log slope ([\d.]+) \+- ([\d.]+)', block.split('middle')[1]).groups())
        test(abs(slope - want) < 4.5 * error, f'{block.splitlines()[0].split(":")[0]}: vertices per log N {slope:.4f} +- {error:.4f}, formula {want:.4f}')
        r = R(l) * R(m) / R(l + m)
        if logs:
            test(abs(rate / r - 1) < .05, f'  changes per log slope {rate:.5f}, still {100 * (1 - rate / r):.1f} percent below the limit {r:.5f}')
        else:
            test(abs(rate - r) < 4.5 * se + .001 * r, f'  changes per log slope {rate:.5f} +- {se:.5f}, formula {r:.5f}')
            pair = re.search(r"E\(x\+x'\) ([\d.]+) \+- ([\d.]+).*E\(xx'\) ([\d.]+) \+- ([\d.]+)", block)
            a, ea, b, eb = map(float, pair.groups())
            ta, tb = (2 * l + 1) / (l + m + 1), 2 * l * (2 * l + 1) / ((2 * l + 2 * m + 2) * (2 * l + 2 * m + 1))
            test(abs(a - ta) < 4.5 * ea + .001 * ta and abs(b - tb) < 4.5 * eb + .001 * tb,
                 f'  at a change: trace {a:.4f} against {ta:.4f}, determinant {b:.4f} against {tb:.4f}')
    c, e = map(float, re.search(r'B\. .*changes ([\d.]+) \+- ([\d.]+)', x).groups())
    # R(7/2) times the mean of sd_b(0, 1, 2.5) for b uniform on the simplex, by the midpoint rule in the coordinates b2 = p, b3 = (1-p)q
    n, total = 400, 0.
    for i in range(n):
        p = (i + .5) / n
        for j in range(n):
            q = (1 - p) * (j + .5) / n
            total += 2 * (1 - p) * math.sqrt(p + 6.25 * q - (p + 2.5 * q) ** 2)
    want = R(3.5) * total / n ** 2
    test(abs(c - want) < 4.5 * e, f'three coordinates: changes {c:.4f} +- {e:.4f}, formula {want:.4f}')


dict(formulas=formulas, paths=paths, corners=corners)[sys.argv[1]]()
print('all in order' if not bad else f'{bad} bad lines')
sys.exit(bool(bad))
