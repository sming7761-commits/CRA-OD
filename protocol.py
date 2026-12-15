"""Frozen CPU protocol and local random generator."""
import os, sys
from pathlib import Path
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[var]='1'
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
RESULTS=ROOT/'results'
PAPER=ROOT/'paper'
RESULTS.mkdir(exist_ok=True)
os.environ['NUMBA_CACHE_DIR']=str(ROOT/'.cache')
import numpy as np
def noise(rng,law,n):
    """Use the same draw order and binary64 constants as the CRA-FI noise laws."""
    if law == "gaussian":
        return rng.normal(size=n)
    if law == "t5":
        return rng.standard_t(5,n)*np.sqrt(.6)
    if law == "exp":
        return rng.exponential(size=n)-1.
    if law != "skew_mix":
        raise ValueError(law)
    left = rng.random(n) < .85
    low, high = rng.normal(-.35,.6,n), rng.normal(1.98333333333333,.6,n)
    return np.where(left,low,high)/np.sqrt(.36+.85*.35**2+.15*1.98333333333333**2)

LAWS=('gaussian','t5','exp','skew_mix')
PLANS={'FI':(128,160,160),'B':(112,224,112),'G':(0,224,224),
       'J2':(90,179,179),'J3':(149,150,149),'JG':(131,131,186)}
# Joint block design J3 and rounded normal scores are primary. Equal total cost per plan.
BASE=73141200
REPS=2048
PAIR=256
def sample(law,i):
    rng=np.random.default_rng(BASE+10000*LAWS.index(law)+i)
    return noise(rng,law,149+224+224)
def split(x,plan,truth):
    r,l,h=PLANS[plan]
    return (x[...,:r],x[...,149:149+l]-{'H':0.,'B':.4,'G':.3}[truth],
            x[...,373:373+h]-{'H':0.,'B':.4,'G':.6}[truth])

