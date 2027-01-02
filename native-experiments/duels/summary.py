"""Observed selection frequencies and Pearson discrepancies from the model."""
from pathlib import Path
from csv import DictReader
from math import sqrt

print("ratio method calls se pairs top target Pearson divergence depth")
with Path(__file__).with_name("result.csv").open() as stream:
    for r in DictReader(stream):
        a, n = int(r["ratio"]), int(r["trials"])
        x = [int(r[f"wins{i}"]) for i in range(64)]
        assert sum(x) == n
        expected = [w * n / (a + 63) for w in [a] + [1]*63]
        chi = sum((u-v)**2/v for u, v in zip(x, expected))
        calls = int(r["calls"]) / n
        se = sqrt(max(0., int(r["squared_calls"]) / n - calls**2)/(n-1))
        print(a, r["method"], f"{calls:.3f} {se:.3f}", round(int(r["pairs"]) / n, 2),
              f"{x[0]/n:.6f} {expected[0]/n:.6f} {chi:.2f} {chi/n:.6f}", r["depth"])
