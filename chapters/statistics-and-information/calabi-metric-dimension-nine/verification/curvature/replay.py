"""Rerun the four programs of this directory and compare each output with expected/. About a minute.

  uv run --no-project --python 3.14 --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath==1.3.0 --with gmpy2==2.3.2 python replay.py

It writes nothing beside the scripts. With --write DIR it also saves the new outputs in DIR. The last line is ALL PASSED if every program
ends with status 0 and every output is identical.
"""
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
RUNS = {
    'curvature': ['curvature_identities.py'],
    'orders': ['first_negative.py 600 9000 10', 'first_negative.py 130 2500 11-400 10000 1000000 10000000'],
    'orders-exact': ['hankel_exact.py 12 20 100 1000'],
    'height': ['zero_height.py 32'],
}


def main():
    save = Path(sys.argv[2]) if sys.argv[1:2] == ['--write'] else None
    bad = 0
    for name, commands in RUNS.items():
        text, ok = '', True
        for command in commands:
            words = command.split()
            done = subprocess.run([sys.executable, str(HERE / words[0])] + words[1:], capture_output=True, text=True,
                                  env=os.environ | {'PYTHONDONTWRITEBYTECODE': '1'})
            text += f'$ {command}\n{done.stdout}'
            ok &= done.returncode == 0
            if done.returncode:
                print(done.stderr[-500:])
        if save:
            (save / f'{name}.txt').write_text(text)
        saved = HERE / f'expected/{name}.txt'
        ok &= saved.is_file() and saved.read_text() == text
        bad += not ok
        print(f'{name}: {"passed" if ok else "FAILED"}', flush=True)
    print('ALL PASSED' if not bad else f'{bad} PROBLEMS')
    return bool(bad)


if __name__ == '__main__':
    sys.exit(main())
