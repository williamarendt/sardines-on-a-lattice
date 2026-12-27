"""Default checks use the standard library. --full adds all large computations."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
from model import HERE
import checks
import shapes


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--serial',action='store_true',help='compile without OpenMP')
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit("Please run without -O. The checks rely on assertions.")
    checks.main()
    if not args.full:
        return
    shapes.verify(7)
    shapes.verify(8)
    os.environ.setdefault('OMP_NUM_THREADS','6')
    with tempfile.TemporaryDirectory() as tmp:
        for name,output in [('noise','noise'),('listen','listen'),('triples','successes'),('catalogue','catalogue')]:
            target=Path(tmp)/(name+'.exe')
            cmd=[os.environ.get('CXX','g++'),'-std=c++17','-O3']
            if not args.serial:
                cmd.append('-fopenmp')
            subprocess.run(cmd+[str(HERE/'src'/(name+'.cpp')),'-o',str(target)],check=True)
            result=subprocess.check_output([str(target)],cwd=HERE,text=True)
            expected=(HERE/'data'/(output+'.txt')).read_text()
            assert result.splitlines()==expected.splitlines(),name
            print("Matched",output+".txt",flush=True)


if __name__=='__main__':
    main()
