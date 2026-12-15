"""Deterministic fixed-quota calculations. No episode generation."""
from math import sqrt, pi, exp, expm1, hypot
from scipy.special import ndtr, ndtri
from scipy.optimize import brentq,root
from scipy.integrate import quad,quad_vec
import numpy as np
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parent
Z=ndtri(.95)

def pars(r, delta, M=448, a=.4, g=.3, sd=1.):
    T=M-r
    if not (0<r<M and .15-1e-14<=6*a*r/(M+8*r)<=1 and .15<=1.5*g<=2):
        raise ValueError('Infeasible least-favourable pair or quota')
    p=a*T*sqrt(r)/((M+8*r)*sd)
    q=3*a*r*sqrt(T)/((M+8*r)*sd)
    return p,q,hypot(p,q),g*sqrt(T)/(2*sd),delta*sqrt(r)/sd,(delta+a-1.5*g)*sqrt(T)/sd

def phi(x):return exp(-x*x/2)/sqrt(2*pi)
def prob(a,b):return ndtr(-a)-ndtr(-b)

def box(r,delta,x0,x1,y0,y1,w=4.):
    p,q,s,t,h,b=pars(r,delta)
    B=p*x0-q*y1+s*(s-Z)
    G=t*(y0-Z-abs(b))
    logR=min(h*x0,h*x1)-h*h/2+t*y0-t*t/2-abs(b)*w-b*b/2-t*abs(b)
    assert min(B,G)>0 and x0>0 and y0>0
    # Conservative elementary density and Mills bounds. No quadrature needed.
    mass=(x1-x0)*phi(x1)*((y1-y0)*phi(y1)-(phi(w)/w if abs(b)>1e-14 else 0))
    assert mass>0
    return mass*min(-expm1(-B),exp(logR)*(-expm1(-G)))

def aligned(r,weight=1.):
    """Integral of min(weight * B excess, G excess) under the bias target."""
    p,q,s,t,h,b=pars(r,1.5*.3-.4)
    assert abs(b)<1e-14
    x0=(q*Z-s*(s-Z))/p
    def integrand(x):
        y1=(p*x+s*(s-Z))/q
        if y1<=Z:return 0.
        def diff(y):
            return -weight*expm1(q*(y-y1))-exp(h*x-h*h/2+t*Z-t*t/2)*expm1(t*(y-Z))
        y=brentq(diff,Z,y1)
        left=exp(h*x-h*h/2)*(prob(Z-t,y-t)-exp(t*Z-t*t/2)*prob(Z,y))
        right=weight*(prob(y,y1)-exp(q*q/2-q*y1)*prob(y-q,y1-q))
        return phi(x)*(left+right)
    # nominal omitted tail <= weight * Phi(-12); finite domain avoids overflow
    val,err=quad(integrand,x0,12,epsabs=2e-14,epsrel=2e-11,limit=150)
    return val,err

def relaxed(r=112):
    """Sharp aligned simple-pair sum, common to all policies. Unit weights."""
    p,q,s,t,h,b=pars(r,1.5*.3-.4)
    assert abs(b)<1e-14
    def chances(zs):
        u,v=zs
        def inner(x):
            yb=(p*x+s*(s-u))/q
            lo,hi=yb,v
            if yb>v:
                def diff(y):
                    return -expm1(q*(y-yb))-exp(h*x-h*h/2+t*v-t*t/2)*expm1(t*(y-v))
                lo=hi=brentq(diff,v,yb,xtol=1e-14)
            return np.array([phi(x)*ndtr(lo),phi(x-h)*ndtr(t-hi),
                             phi(x+p)*ndtr(lo-q),phi(x-h)*ndtr(-hi)])
        start=(q*v-s*(s-u))/p
        return quad_vec(inner,-13.,13.,epsabs=1.e-13,epsrel=1.e-12,points=[start])
    sol=root(lambda zs:chances(zs)[0][2:]-.05,[Z,Z],tol=1e-11)
    v,err=chances(sol.x)
    assert max(abs(v[2:]-.05))<1e-10
    prices=np.exp(np.array([s,t])*sol.x-.5*np.array([s*s,t*t]))
    dual=sum(v[:2])+np.dot(prices,.05-v[2:])
    primal=np.dot(v[:2],np.minimum(1,.05/v[2:]))
    return [*sol.x,*v,primal,dual,ndtr(s-Z)+ndtr(t-Z)-dual,err]

def rows():
    for r in [56,88,112,128,148,149,224]:
        p,q,s,t,_,_=pars(r,0)
        loss,err=aligned(r)
        yield (r,448-r,2*q/sqrt(448-r),ndtr(.15*sqrt(r*(448-r)/448)-Z),ndtr(s-Z),ndtr(t-Z),loss,err)
if __name__=='__main__':
    data=list(rows())
    for line in data:print(line)
    print('elementary equal:',box(112,0,4.25,4.55,2.65,2.85))
    print('elementary aligned:',box(112,.05,2.65,3.05,1.75,1.95))
    result=relaxed()
    print('aligned relaxed:',result)
    with (ROOT/'relaxed.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['u','v','power_B','power_G','size_B','size_G','primal','dual','sum_deficit','estimated_error'])
        writer.writerow(result)
    with (ROOT/'bounds.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['r','T','gain_LF','UH','UB','UG','aligned_overlap','quadrature_error_estimate'])
        writer.writerows(data)

