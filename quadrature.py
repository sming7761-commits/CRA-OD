"""Integrate the full three-class Gaussian rule, without generating observations."""
from tables import *
from scipy.integrate import quad_vec
from scipy.special import ndtr
def probabilities(plan,t):
    r,l,h=PLANS[plan]
    assert r*l*h>0
    vc=1/r+1/h;vy=1/l+1/h;vx=vc+4/l
    c0,y0={'H':(0,0),'B':(.4,0),'G':(.6,.3)}[t]
    sc=sqrt(vc); sy=sqrt(vy-1/(h*h*vc))
    kh=norm.isf(.05)*sc
    a=norm.isf(.025)
    bmin=.15-a*sc;gmin=.30-a*sc
    q=a*sqrt(vy);d=a*sqrt(vx)
    def fn(z):
        c=c0+sc*z
        my=y0+(c-c0)/(h*vc)
        x=(c-d)/2
        lo,hi=sorted([x,q])
        u,v=ndtr([(lo-my)/sy,(hi-my)/sy])
        yvalues=[lo-1,(lo+hi)/2,hi+1]
        out=np.zeros(8)
        for y,w in zip(yvalues,[u,v-u,1-v]):
            mask=int(c<=kh)+2*int(c>=bmin and y<=q)+4*int(c>=gmin and y>=x)
            out[mask]+=w
        return out*np.exp(-z*z/2)/sqrt(2*np.pi)
    points=[(c-c0)/sc for c in [kh,bmin,gmin,d+2*q]]
    v,err=quad_vec(fn,-np.inf,np.inf,points=points,epsabs=1e-11,epsrel=1e-11)
    assert abs(sum(v)-1)<1e-9 and err<1e-8
    return v
if __name__=='__main__':
    rows=[];tex=[]
    F=np.load(RESULTS/'outcomes.npz')
    for plan in PLANS:
        if plan=='G':continue
        line=[plan]
        for t in 'HBG':
            v=probabilities(plan,t);truth=1<<'HBG'.index(t)
            record=dict(plan=plan,truth=t,**{'mask'+str(i):float(p) for i,p in enumerate(v)})
            correct=v[truth]; wrong=sum(v[[1,2,4]])-correct
            rate=np.mean(F[key('gaussian',plan,t,'Z')][2]==truth)
            record.update(correct=correct,wrong=wrong,empirical=rate)
            line.extend([fmt(correct),fmt(rate)])
            rows.append(record)
        tex.append(line)
    write('gaussian_joint.csv',rows);write_tex('integral',tex)

