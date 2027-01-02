"""Build and verify the native and WebAssembly experiments with Rust 1.100.0."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
RUST = ["rustc", "+1.100.0", "--edition=2021", "-Copt-level=3"]
CASES = [
    (0, 32, 511, 10, 256), (0, 32, 4095, 10, 32), (0, 32, 16383, 10, 8),
    (1, 5, 100, 10, 8192), (1, 5, 1000, 10, 1024), (1, 5, 10000, 10, 128),
    *((2, case, 100000, 0, 2) for case in range(4)),
    (3, 8, 1024, 0, 8), (3, 32, 1024, 0, 1), (3, 64, 1024, 0, 1),
    *((4, size, 16, 12, 1) for size in (1024, 16384, 131072)),
    *((5, 10, 4, size, count) for size, count in [(256,512),(4096,32),(65536,2)]),
]
ROUNDS = 8


def run(*args):
    return subprocess.run(args, cwd=ROOT, text=True, check=True, stdout=subprocess.PIPE).stdout


def build(work):
    run(*RUST, "--test", "experiment.rs", "-o", work/"checks")
    run(work/"checks")
    run(*RUST, "-Cpanic=abort", "-Cstrip=symbols", "--target=wasm32-unknown-unknown",
        "--crate-type=cdylib", "experiment.rs", "-o", work/"experiment.wasm")
    lib = work/"libexperiment.rlib"
    run(*RUST, "-Ctarget-cpu=native", "--crate-type=rlib", "experiment.rs", "-o", lib)
    run(*RUST, "-Ctarget-cpu=native", "timing.rs", "--extern", f"experiment={lib}",
        "-o", work/"timing")


def measure(work, case, verify):
    a, b, c, d, count = case
    rounds = 1 if verify else ROUNDS
    if verify:
        count = 1
    raw = run(work/"timing", *map(str, (a, b, c, d, count, rounds)))
    first, second, *samples = map(json.loads, raw.splitlines())
    assert len(samples) == rounds and all(len(s) == 2 and min(s) > 0 for s in samples)
    assert len(first) == len(second) == 4
    if a in (0,1,5):
        assert first == second
    if a == 3:
        assert (first[0], first[2]) == (second[0], second[2]) and first[1] <= second[1] == second[0]
    return dict(inputs=[a,b,c,d], calls=count, elapsed_ns=samples, answers=[first,second])


def dump(obj):
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False)+"\n"


def fingerprint(path):
    data = path.read_bytes()
    return dict(sha256=hashlib.sha256(data).hexdigest(), bytes=len(data))


def record(work, destination):
    cpu = next(line.split(":",1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith("model name"))
    affinity = sorted(os.sched_getaffinity(0))
    assert len(affinity) == 1, "pin one CPU using taskset"
    out = dict(cpu=cpu, core=affinity[0], platform=platform.machine(), rust=run(*RUST,"-V").strip(),
               rounds=ROUNDS, cases=[measure(work,p,False) for p in CASES])
    destination.mkdir(parents=True, exist_ok=True)
    (destination/"native.json").write_text(dump(out))
    (destination/"experiment.wasm").write_bytes((work/"experiment.wasm").read_bytes())
    paths = [*ROOT.rglob("*.rs"), ROOT/"replay.py", destination/"native.json", destination/"experiment.wasm", ROOT/"overlap.jsonl"]
    (destination/"hashes.json").write_text(dump({source_key(p):fingerprint(p) for p in paths}))


def source_key(path):
    return str(path.relative_to(ROOT)) if path.suffix==".rs" else path.name


def verify_sweep(work, full):
    import math
    seen = set()
    for line in (ROOT/"overlap.jsonl").read_text().splitlines():
        m, denom, trials, errors, total, square = json.loads(line)
        assert trials==8192 and 0<=errors<=trials and (m, denom) not in seen
        seen.add((m,denom))
        n = m * 4096
        union = n * (2 - 1/denom)
        expected = m * math.exp(union * math.log1p(-1/n))
        variance = (square-total*total/trials)/(trials-1)
        assert variance>0 and abs(total/trials-expected)<6*math.sqrt(variance/trials)
    assert seen=={(m,d) for m in (1024,4096,16384,65536,131072) for d in (8,16)}
    if full:
        run(*RUST,"-Ctarget-cpu=native","sweep.rs","--extern",f"experiment={work}/libexperiment.rlib","-o",work/"sweep")
        assert run(work/"sweep","8192") == (ROOT/"overlap.jsonl").read_text()


def check(work):
    manifest = json.loads((ROOT/"hashes.json").read_text())
    assert set(manifest) == {source_key(p) for p in ROOT.rglob("*.rs")}|{"overlap.jsonl","experiment.wasm","replay.py","native.json"}
    for name, expected in manifest.items():
        assert fingerprint(ROOT/name) == expected, name
    assert fingerprint(work/"experiment.wasm") == manifest["experiment.wasm"]
    out = json.loads((ROOT/"native.json").read_text())
    assert out["rounds"] == ROUNDS
    for p,row in zip(CASES,out["cases"],strict=True):
        fresh = measure(work,p,True)
        assert p[4] == row["calls"] and row["inputs"] == fresh["inputs"]
        assert row["answers"] == fresh["answers"]
        assert len(row["elapsed_ns"]) == ROUNDS
        assert all(len(s) == 2 and min(s)>0 for s in row["elapsed_ns"])
        times = [median(s)/row["calls"]/1e6 for s in zip(*row["elapsed_ns"])]
        print(row["inputs"], *(f"{t:.6f}" for t in times), f"{times[1]/times[0]:.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",type=Path,metavar="OUTPUT",help="collect fresh native samples")
    parser.add_argument("--sweep",action="store_true",help="repeat all fixed-load trials")
    options = parser.parse_args()
    if not __debug__:
        parser.error("checks require Python assertions")
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        build(work)
        verify_sweep(work, options.sweep)
        if options.record:
            record(work, options.record.resolve())
        else:
            check(work)
