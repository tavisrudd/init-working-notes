"""Largest empirical class error over six loads and two possible overlaps."""
from csv import DictReader
from pathlib import Path

with Path(__file__).with_name("result.csv").open() as stream:
    data = list(DictReader(stream))
assert len(data)==468
print("bits buckets binary-profile geometric-profile split-profile split-plugin split-ties")
for bits in range(4,9):
    for m in [1024,4096,16384]:
        subset = [r for r in data if int(r["bits"])==bits and int(r["buckets"])==m]
        def worst(name, method="profile"):
            rows = [r for r in subset if r["layout"] == name]
            if not rows:
                return "-"
            assert len(rows) == 12
            return f'{100*max(int(r[method+"_errors"])/int(r["trials"]) for r in rows):.3f}'
        print(bits,m,worst("binary"),worst("geometric"),worst("split"),
              worst("split","plugin"),worst("split","tie"))
