"""Rerun every certificate of this chapter and compare it with the saved output in expected/.

  uv run --no-project --python 3.14 --with python-flint==0.9.0 --with numpy==2.5.5 --with scipy==1.18.1 python replay.py [--jobs N] [--only NAME ...] [--write DIR]

It needs g++ on x86-64. It writes nothing beside the scripts. It passes if every file matches SHA256SUMS and every run
exits with status 0 and reaches the same verdict as the saved run. It also says whether the whole output is identical,
which can fail on another platform or with other library versions, since floating point proposes the steps.
"""
import argparse
import concurrent.futures
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
COVER = ('-3.078125', '-2.75', '0.75', '1.25', '4.5')       # -3.078125 is the default start of cover_certificate.py for 9.69
ARB = {
    'loop': ['loop_certificate.py 0 0.30151135 0.001'],
    'loop-ten': ['dimension_ten.py'],
    'window-edge': ['window_certificate.py loop 9.7095 9.7101 0.0002'],
    'window-1': ['window_certificate.py loop 9.71 9.76 0.0002'],
    'window-2': ['window_certificate.py loop 9.76 11 0.0005'],
    'strip-1': ['edge_certificate.py 9.69 9.70 0.0002'],
    'strip-2': ['edge_certificate.py 9.70 9.71 0.0002'],
} | {f'cover-{i + 1}': [f'cover_certificate.py 9.69 {COVER[i]} {COVER[i + 1]}'] for i in range(4)}
POINTS = ('10 4.9 6.0 4.745 4.765', '11 5.1 6.2 4.8 4.85', '12 5.4 6.5 4.9 5.0', '20 7.1 8.3 5.2 5.4', '50 11 12.4 5 6',
          '100 15.6 16.8 5 6', '9.7 4.8 5.9 4.7123 4.7124', '9.71 4.8 5.9 4.7135 4.7145', '9.72 4.8 5.9 4.7135 4.716',
          '9.76 4.8 5.9 4.72 4.725', '9.8 4.8 5.9 4.725 4.73', '9.9 4.8 5.9 4.735 4.75', '10.5 4.8 5.9 4.76 4.8')
NATIVE = {
    'interval-selftest': ['selftest'],
    'interval-loop': ['cover 0 0.3015113446 0.0005'],
    'interval-points': [f'pointn {p}' for p in POINTS],
}


def verdicts(text):
    """The lines that state a result, without counts and widths."""
    return [re.split(r': cells|: columns|\(P there|, max K|, nondegenerate', line)[0].strip() for line in text.splitlines()
            if re.match(r'CERTIFIED|COVERED|FAILED|violations', line)]


def run(name, native):
    text = ''
    for command in (ARB | NATIVE)[name]:
        words = command.split()
        first = [str(native / words[0])] if name in NATIVE else [sys.executable, str(HERE / 'arb' / words[0])]
        done = subprocess.run(first + words[1:], capture_output=True, text=True,
                              env=os.environ | {'PYTHONDONTWRITEBYTECODE': '1', 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'})
        text += f'$ {command}\n{done.stdout}'
        if done.returncode:
            return text + f'EXIT STATUS {done.returncode}\n{done.stderr[-500:]}'
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--only', nargs='+', choices=sorted(ARB | NATIVE), default=list(ARB | NATIVE))
    parser.add_argument('--write', type=Path, help='also save the new outputs in this directory')
    args = parser.parse_args()
    bad = 0
    for line in (HERE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != digest:
            print(f'{name}: hash differs')
            bad += 1
    with tempfile.TemporaryDirectory() as directory:
        native = Path(directory)
        if any(name in NATIVE for name in args.only):
            for program in ('selftest', 'cover', 'pointn'):
                subprocess.run(['g++', '-std=c++17', '-O2', '-frounding-math', '-ffp-contract=off', '-fno-fast-math',
                                '-o', str(native / program), str(HERE / f'interval/{program}.cpp')], check=True)
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            for name, text in zip(args.only, pool.map(lambda n: run(n, native), args.only)):
                if args.write:
                    (args.write / f'{name}.txt').write_text(text)
                saved = HERE / f'expected/{name}.txt'
                old = saved.read_text() if saved.is_file() else ''
                ok = 'EXIT STATUS' not in text and 'FAILED' not in text and verdicts(text) == verdicts(old) != []
                bad += not ok
                print(f'{name}: {"passed" if ok else "FAILED"}, output {"identical" if text == old else "differs"}', flush=True)
    print('ALL PASSED' if not bad else f'{bad} PROBLEMS')
    return bool(bad)


if __name__ == '__main__':
    sys.exit(main())
