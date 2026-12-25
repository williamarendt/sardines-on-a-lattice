"""The Long Way Home. All outputs go to a temporary directory."""
from argparse import ArgumentParser
from pathlib import Path
import os
import subprocess as sp
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DATA, SRC = HERE/'data', HERE/'experiments'

def check(path, stored):
    if path.read_text().splitlines()!=stored.read_text().splitlines():
        raise ValueError('Mismatch in '+stored.name)
    print('Matched',stored.name,flush=True)

def main():
    p=ArgumentParser()
    p.add_argument('--bound',action='store_true',help='rebuild both finite upper-bound certificates with g++')
    p.add_argument('--full',action='store_true',help='also repeat both necklace censuses')
    args=p.parse_args()
    with TemporaryDirectory() as tmp:
        root=Path(tmp)
        def compile_it(key):
            out=root/(key+('.exe' if os.name=='nt' else ''))
            sp.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',str(SRC/(key+'.cpp')),'-o',str(out)],check=True,cwd=root)
            return str(out)
        if args.full or args.bound:
            for key in ['small','bound']:
                exe=compile_it(key)
                tmpout=root/(key+'.txt')
                with tmpout.open('wb') as f:
                    sp.run([exe],check=True,stdout=f,cwd=root)
                check(tmpout,DATA/tmpout.name)
        if args.full:
            filt=compile_it('filter')
            run=compile_it('rings')
            sp.run([filt,'22'],check=True,cwd=root)
            for flag,last,filename,table in [('0','29','plain.txt','unfiltered.txt'),('22','46','primitive.txt','maxima.txt')]:
                txt,log=root/filename,root/table
                with txt.open('wb') as f,log.open('wb') as g:
                    sp.run([run,'3',last,flag],check=True,cwd=root,stdout=f,stderr=g)
                raw=[r.split() for r in log.read_text().splitlines()]
                log.write_text(''.join(' '.join(r if flag=='0' else r[:8])+'\n' for r in raw))
                check(log,DATA/table)
            check(root/'basins.txt',DATA/'basins.txt')
            check(root/'primitive.txt',DATA/'primitive.txt')
            expected=sorted((root/'plain.txt').read_text().splitlines())
            retained=sorted(r for r in (root/'primitive.txt').read_text().splitlines() if int(r.split()[0])<=29)
            if expected!=retained:
                raise ValueError('Different primitive orbit sets through 29')
            print('Both censuses agree through 29.',flush=True)
        sp.run([sys.executable,'-B',str(SRC/'verify.py')],check=True,cwd=root)

if __name__=='__main__':
    main()
