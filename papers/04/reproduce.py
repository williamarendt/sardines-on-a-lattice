"""Check the proof first. Numerical observations are optional."""
import argparse
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import catalogue
import certificate
from model import A, C, check, step, table

ROOT = Path(__file__).resolve().parent


def compare(name, result):
    path = ROOT / 'data' / name
    check(path.read_text(encoding='utf-8') == result, 'file mismatch', name)
    print('OK', name, flush=True)


def check_prefix(exe, limit=32):
    """Check all stored sites, including the cut once 2t exceeds limit."""
    observed = subprocess.check_output(
        [str(exe), str(limit), '--rows'], text=True
    ).splitlines()
    expected = []
    histories = [{(0, 0)}, {(0, 0)}]
    for t in range(1, limit + 1):
        for p, word in enumerate((A, C)):
            histories[p] = step(histories[p], table(word))
            for r in range(-t, t + 1):
                expected.append(''.join(
                    '1' if (r, 2*t-j) in histories[p] else '0'
                    for j in range(min(limit, 2*t) + 1)
                ))
    check(observed == expected, 'C++ prefix disagrees with the plane')
    print('OK independent C++ prefix, both rules through tick', limit, flush=True)


def check_prefix_torus(exe, limit=384):
    """Repeat the long-run code with a shorter cutoff and check every prefix bit."""
    import numpy as np
    from experiments import frames
    cmd = [str(exe), str(limit), '--rows']
    sims = [frames(word, limit) for word in (A, C)]
    for sim in sims:
        next(sim)
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        for t in range(1, limit + 1):
            width = min(limit, 2*t) + 1
            for sim in sims:
                expected = next(sim)[:, ::-1][:, :width]
                rows = ''.join(proc.stdout.readline().strip() for _ in range(2*t+1))
                bits = np.frombuffer(rows.encode('ascii'), dtype=np.uint8) - ord('0')
                check(np.array_equal(bits, expected.ravel()), 'prefix versus torus', t)
        check(proc.stdout.read() == '' and proc.wait() == 0, 'prefix failed')
    print('OK C++ prefix and torus, both rules through tick', limit, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true',
                        help='check NumPy histories through 384')
    parser.add_argument('--long', action='store_true',
                        help='also run the extended triangle test with C++17')
    args = parser.parse_args()
    compare('catalogue.txt', catalogue.run())
    compare('certificate.txt', certificate.run())
    if args.full or args.long:
        import experiments
        experiments.cross_check()
        print('OK plane and torus, 12 tables at ticks 0 through 28', flush=True)
        for name, value in experiments.run().items():
            compare(name, value)
    if args.long:
        compiler = shutil.which('g++') or shutil.which('clang++')
        check(compiler, 'Install a C++17 compiler')
        with TemporaryDirectory() as output:
            exe = Path(output) / 'test.exe'
            subprocess.run([compiler, '-O3', '-std=c++17',
                            str(ROOT / 'wedge.cpp'), '-o', str(exe)], check=True)
            check_prefix(exe)
            check_prefix_torus(exe)
            result = subprocess.check_output([str(exe), '1536'], text=True)
            compare('wedge.txt', result)


if __name__ == '__main__':
    main()
