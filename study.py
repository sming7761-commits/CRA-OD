"""One fixed-budget run. Execute once after baseline.py. No parameter selection."""
from protocol import *
from functools import lru_cache
from scipy.stats import norm
import csv
from time import perf_counter

@lru_cache(None)
def critical(n,kind):
    """Exact integer signed-score tails via packed generating polynomial."""
    i=np.arange(1,n+1)
    weights={'Sign':np.ones(n,int),'Wilcoxon':i,
             'NS':np.rint(100*norm.ppf(.5+i/(2*(n+1)))).astype(int)}[kind]
    bits=(n//8+1)*8
    poly=1
    for w in weights:
        poly+=poly<<(int(w)*bits)
    k=int(weights.sum())
    counts=poly.to_bytes((k+1)*(bits//8),'little')
    stride=bits//8
    total=0
    cut={}
    for j in range(k,-1,-1):
        total+=int.from_bytes(counts[stride*j:stride*(j+1)],'little')
        for den in (20,40):
            if total*den>(1<<n) and den not in cut:cut[den]=j+1
    assert total==1<<n and np.all(weights>0)
    return weights,cut

def test(x,kind):
    # positive-shift rejections at .05 and .025
    n=x.shape[1]
    assert n and np.all(x!=0.)
    if kind=='Sign':
        t=(x>0).sum(1)
    else:
        idx=np.argsort(abs(x),axis=1)
        pos=np.take_along_axis(x>0,idx,axis=1)
        assert np.all(np.diff(np.take_along_axis(abs(x),idx,axis=1),axis=1)>0)
        t=pos@critical(n,kind)[0]
    cut=critical(n,kind)[1]
    return t>=cut[20],t>=cut[40]

def ztest(x,var):
    return tuple(x>=norm.isf(1/d)*np.sqrt(var) for d in (20,40))

def evaluate(R,L,H,kind):
    r,l,h=map(lambda x:x.shape[1],(R,L,H))
    size=L.shape[0]
    m,k,p=min(r,l//2,h),min(l,h),min(r,h)
    if kind=='Z':
        q=ztest(L.mean(1)-H.mean(1),1/l+1/h)
    else:
        q=test(L[:,:k]-H[:,:k],kind)
    if not r:
        # Without R, healthy and bias cannot be separated under unknown location.
        return np.zeros(size,bool),q[0],np.where(q[0],4,3)
    if kind=='Z':
        C=R.mean(1)-H.mean(1)
        d=ztest(R.mean(1)-2*L.mean(1)+H.mean(1),1/r+4/l+1/h)
        gate=lambda x:ztest(x,1/r+1/h)
    else:
        d=test(R[:,:m]+H[:,:m]-L[:,:2*m:2]-L[:,1:2*m:2],kind)
        C=R[:,:p]-H[:,:p]
        gate=lambda x:test(x,kind)
    keepH=~gate(C)[0]
    keepB=~(q[1]|gate(.15-C)[1])
    keepG=~(d[1]|gate(.30-C)[1])
    return d[0],q[0],keepH.astype(int)+2*keepB+4*keepG

def write(path,rows):
    with (RESULTS/path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run():
    assert not (RESULTS/'outcomes.npz').exists()
    tic=perf_counter()
    out={}
    for law in LAWS:
        X=np.stack([sample(law,i) for i in range(REPS)])
        for plan,(r,l,h) in PLANS.items():
            assert r+l+h==448
            for truth in 'HBG':
                data=split(X,plan,truth)
                for method in ('Sign','Wilcoxon','NS','Z'):
                    d,q,S=evaluate(*data,method)
                    out['_'.join((law,plan,truth,method))]=np.array([d,q,S],np.uint8)
        print(law,round(perf_counter()-tic,2),flush=True)
    np.savez_compressed(RESULTS/'outcomes.npz',**out)
if __name__=='__main__':run()

