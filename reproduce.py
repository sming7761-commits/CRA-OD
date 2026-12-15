"""Default path regenerates reported material from archived outcomes only."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, subprocess, sys, shutil, csv, math

HERE=Path(__file__).resolve().parent
FILES=('study.py','tables.py','protocol.py','quadrature.py','baseline.py','bounds.py','figures.py')

def check(actual,reference):
    def same(x,y):
        if x==y: return True
        try: return math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-11)
        except ValueError: return False
    with actual.open(newline='') as a, reference.open(newline='') as b:
        new,old=list(csv.reader(a)),list(csv.reader(b))
    if len(new)!=len(old): raise ValueError(reference.name+' row count')
    for i,(s,t) in enumerate(zip(new,old),1):
        if len(s)!=len(t) or not all(same(x,y) for x,y in zip(s,t)):
            raise ValueError(f'{reference.name} row {i} differs')

def run(args):
    target=HERE/'build'
    target.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=target) as td:
        tmp=Path(td)
        for name in FILES:shutil.copyfile(HERE/name,tmp/name)
        out=tmp/'results'
        out.mkdir()
        (tmp/'paper').mkdir()
        def invoke(name):
            subprocess.run([sys.executable,'-B',name+'.py'],cwd=tmp,check=True)
        if args.theory:
            invoke('bounds')
            for name in ['bounds.csv','relaxed.csv']:
                check(tmp/name,HERE/'results'/name)
                shutil.copyfile(tmp/name,target/name)
            print('Both analytical tables agree.')
            return
        if args.baseline:
            invoke('baseline')
            check(out/'cra.csv',HERE/'results'/'cra.csv')
            shutil.copyfile(out/'cra.csv',target/'cra.csv')
            print('The paired decisions and sample counts agree.')
            return
        shutil.copyfile(HERE/'results'/'cra.csv',out/'cra.csv')
        if args.study:
            import numpy as np
            invoke('study')
            with np.load(out/'outcomes.npz') as new,np.load(HERE/'results'/'outcomes.npz') as frozen:
                if set(new.files)!=set(frozen.files) or any(not np.array_equal(new[k],frozen[k]) for k in frozen.files):
                    raise ValueError('The episode outcomes differ.')
        else:
            shutil.copyfile(HERE/'results'/'outcomes.npz',out/'outcomes.npz')
        for script in ['tables','quadrature','bounds','figures']:invoke(script)
        for name in ['confirmation','diagnosis','gaussian','gaussian_joint','paired']:
            check(out/(name+'.csv'),HERE/'results'/(name+'.csv'))
        for name in ['bounds.csv','relaxed.csv']:
            check(tmp/name,HERE/'results'/name)
            shutil.copyfile(tmp/name,target/name)
        shutil.copytree(tmp/'paper',target/'paper',dirs_exist_ok=True)
        print('All five summary tables agree. Figures and TeX table bodies are in build/paper.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    opts=parser.add_mutually_exclusive_group()
    opts.add_argument('--theory',action='store_true',help='Recompute the two analytical files only')
    opts.add_argument('--study',action='store_true',help='Replay all fixed-budget decisions with original seeds')
    opts.add_argument('--baseline',action='store_true',help='Replay the original CRA-FI subset using the separate environment')
    run(parser.parse_args())

