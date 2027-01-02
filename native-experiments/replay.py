"""Rebuild a single native experiment. Leave the source tree read-only unless recording."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from statistics import median
from subprocess import check_output, run
import tempfile

ROOT = Path(__file__).resolve().parent
FLAGS = ["rustc", "+1.100.0", "--edition", "2021", "-Ctarget-cpu=native", "-O", "-Dwarnings"]


def digest(path):
    data = path.read_bytes()
    return {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def inventory(folder):
    config = json.loads((folder / "study.json").read_text())
    files = [ROOT / "replay.py", ROOT / "clock.rs", folder / "study.json",
             *sorted(folder.glob("*.rs")), folder / "time.csv"]
    if (folder / "summary.py").exists():
        files.append(folder / "summary.py")
    if config["random"]:
        files.append(ROOT / "random.rs")
    if "args" in config:
        files.append(folder / "result.csv")
    return {str(p.relative_to(ROOT)): digest(p) for p in files}


def timing(path):
    groups = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = (row["case"], row["method"], int(row["units"]))
            values = groups.setdefault(key, [])
            assert int(row["round"]) == len(values) and int(row["ns"]) > 0
            values.append((int(row["ns"]), int(row["result"])))
    assert groups
    checks = {}
    for key, values in groups.items():
        samples, answers = zip(*values)
        assert len(values) >= 8 and len(set(answers)) == 1
        checks[key] = (len(values), answers[0])
        print(*key, *(f"{f(samples)/1e6:.6f}" for f in (min, median, max)), answers[0])
    return checks


def build(folder, temp, source, test):
    exe = temp / (source.stem + ("-test" if test else ""))
    run([*FLAGS, source, "-o", exe] + (["--test"] if test else []), check=True, cwd=folder)
    if test:
        run([exe, "--test-threads=1"], check=True)
    return exe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--quick", action="store_true", help="skip slow stochastic replay only")
    parser.add_argument("--verify", action="store_true", help="only check hashes and timing format")
    args = parser.parse_args()
    folder = ROOT / args.name
    assert folder.resolve().parent == ROOT and not (args.record and (args.quick or args.verify))
    config = json.loads((folder / "study.json").read_text())
    manifest = folder / "manifest.json"
    if not args.record:
        assert json.loads(manifest.read_text())["files"] == inventory(folder)
        expected = timing(folder / "time.csv")
    if args.verify:
        return
    with tempfile.TemporaryDirectory() as d:
        temp = Path(d)
        for name in config["tests"]:
            build(folder, temp, Path(name), True)
        output = folder if args.record else temp
        if "args" in config and not args.quick:
            model = build(folder, temp, Path("main.rs"), False)
            with (temp / "result.csv").open("wb") as stream:
                run([model, *config["args"]], stdout=stream, check=True)
            if not args.record:
                assert digest(temp / "result.csv") == digest(folder / "result.csv")
        bench = build(folder, temp, Path("bench.rs"), False)
        with (temp / "time.csv").open("wb") as stream:
            run([bench], stdout=stream, check=True)
        results = timing(temp / "time.csv")
        if args.record:
            for path in temp.glob("*.csv"):
                (output / path.name).write_bytes(path.read_bytes())
            cpu = next(line.split(":",1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                       if line.startswith("model name"))
            metadata = {"files": inventory(folder), "cpu": cpu, "affinity": sorted(os.sched_getaffinity(0)),
                        "flags": FLAGS, "rustc": check_output([*FLAGS[:2], "-vV"], text=True)}
            manifest.write_text(json.dumps(metadata, indent=2) + "\n")
        else:
            assert results == expected


if __name__ == "__main__":
    main()
