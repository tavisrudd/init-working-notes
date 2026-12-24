"""Builds the table of measured numbers from the stored runs (runs.txt, instances.txt, path_exact.txt) and tests the chi-square values.

No simulation is repeated here. The p-value of a chi-square statistic uses the exact formulas for integer degrees of freedom.
Usage: python3 check_table.py ; the output must equal check_table.txt.
"""
import math, re


def sf(x, k):
    """P(chi-square with k degrees of freedom > x)"""
    if k % 2 == 0:
        t = s = 1.0
        for i in range(1, k // 2):
            t *= x / 2 / i
            s += t
        return math.exp(-x / 2) * s
    s, t = math.erfc(math.sqrt(x / 2)), math.sqrt(2 * x / math.pi) * math.exp(-x / 2)
    for i in range(1, (k + 1) // 2):
        s += t
        t *= x / (2 * i + 1)
    return s


inst = {}
for line in open('instances.txt').read().splitlines()[1:]:
    f = line.split()
    inst[f[0], int(f[1])] = (1 / float(f[5]), float(f[7]))
exact = {}
for line in open('path_exact.txt'):
    f = line.split()
    exact[int(f[1])] = float(f[3])
val, ps, n6 = {}, [], 0
for line in open('runs.txt'):
    m = re.match(r'(\w+)\s+(\w+)-(\d+)\s+outputs\s+(\d+) seed\s+(\d+)\s+mean samples\s+([\d.]+) \+-\s+([\d.]+).*chi2\s+([\d.]+) \((\d+)\)', line)
    if not m:
        continue
    mode, g, n, reps, seed, mean, se, c, df = m.groups()
    val[mode, g, int(n)] = (float(mean), float(se), int(reps))
    if int(df) > 0:
        ps.append(sf(float(c), int(df)))


def num(v):
    if v is None:
        return '-'
    m, s = v[0], v[1]
    return f'{m:.3g}' if m >= 1e6 else f'{m:.0f}'


print('graph      n    1/lambda     R_max   part (b)  rel.err  doubling   Alg. 1    Alg. 2, p=min(1,nD)   part (b)/(R_max log n)')
for g in ('path', 'complete', 'star', 'random'):
    for n in (8, 16, 32, 64, 128, 256, 512):
        s = val.get(('s', g, n))
        if s is None:
            continue
        L, R = inst[g, n]
        a1 = (float((n - 1) ** 2), 0) if g == 'complete' else (exact[n], 0) if g == 'path' and n in exact else val.get(('alg1', g, n))
        print(f"{g:9s}{n:4d}{L:11.1f}{R:10.1f}{num(s):>11s}{100 * s[1] / s[0]:7.1f}%{num(val.get(('b', g, n))):>10s}{num(a1):>10s}{num(val.get(('alg2t', g, n))):>16s}{s[0] / R / math.log(n):22.1f}")
for g in ('complete',):
    for n in (8, 16, 32, 64, 128, 256, 512):
        m, s, _ = val['alg1', g, n]
        assert abs(m - (n - 1) ** 2) < 4.5 * s, (n, m, s)
print('Algorithm 1 on the complete graph: simulated means agree with (n-1)^2 within 4.5 standard errors')
ps.sort()
k = len(ps)
d = max(max((i + 1) / k - p, p - i / k) for i, p in enumerate(ps))
print(f'chi-square tests of the output law: {k}, smallest p-value {ps[0]:.4f}, Kolmogorov distance of the p-values from the uniform law {d:.3f}, 5% point {1.358 / math.sqrt(k):.3f}')
