"""Check every native bundle. Run from a clean checkout on one CPU."""
import argparse
import hashlib
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


def check(directory, mode):
    name = directory.name
    print("Checking", name, flush=True)
    run([sys.executable, "-B", "replay.py", name, *mode], check=True, cwd=directory.parent)
    hashes(directory)
    if (directory/'summary.py').is_file():
        run([sys.executable, '-B', 'summary.py'], check=True, cwd=directory)


def hashes(directory):
    for sums in directory.glob("*.sha256"):
        for line in sums.read_text().splitlines():
            want, filename = line.split("  ", 1)
            assert hashlib.sha256((directory/filename).read_bytes()).hexdigest() == want


def allocations(base, verify):
    hashes(base)
    if verify:
        return
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"audit"
        run(["rustc", "+1.100.0", "--edition", "2021", "-Ctarget-cpu=native", "-O",
             "allocations.rs", "-o", exe], cwd=base, check=True)
        observed = run([exe], capture_output=True, check=True).stdout
        if observed != (base/"allocations.csv").read_bytes():
            raise ValueError("Allocation counts changed. Replay allocations.rs to inspect.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--verify",action="store_true",help="check recorded files and summaries only")
    group.add_argument("--quick",action="store_true",help="compile, test and time without long sweeps")
    args=parser.parse_args()
    base=Path(__file__).resolve().parent
    folders=sorted(p.parent for p in base.glob("*/study.json"))
    assert folders and {d.parent for d in base.glob("*/main.rs")}==set(folders)
    for directory in folders:
        check(directory,["--verify"] if args.verify else ["--quick"] if args.quick else [])
    allocations(base, args.verify)
    print("Passed",len(folders),"native bundles")
