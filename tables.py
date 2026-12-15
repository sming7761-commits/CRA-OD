"""Regenerate all summaries from the fixed outcomes, without running simulations."""
from study import *
from math import sqrt
from collections import defaultdict
from scipy.stats import binom

def write_tex(name,lines):
    (PAPER/(name+'.tex')).write_text('\n'.join(' & '.join(map(str,row))+r' \\' for row in lines)+'\n',encoding='utf8')
def pc(x):return f'{100*np.mean(x):.2f}'
def fmt(x):return f'{100*x:.2f}'
def interval(k,n):
    z=norm.isf(.025);p=k/n; c=1+z*z/n
    a=(p+z*z/(2*n))/c; b=z*sqrt(p*(1-p)/n+z*z/(4*n**2))/c
    return a-b,a+b
def power(v,a):
    return norm.cdf(a/sqrt(v)-norm.isf(.05))
def key(law,plan,t,m):return '_'.join((law,plan,t,m))

if __name__=='__main__':
    sets=defaultdict(list);costs=defaultdict(list)
    with (RESULTS/'cra.csv').open() as f:
        for row in csv.DictReader(f):
            j=key(row['law'],'FI',row['truth'],'CRA')
            assert int(row['rep'])==len(sets[j])
            sets[j].append(sum(2**i for i,y in enumerate('HBG') if y in row['set']))
            costs[j].append(int(row['cost']))
    F=np.load(RESULTS/'outcomes.npz')
    srows=[];prows=[];counts={};pu={}
    def report(law,plan,t,m,sz):
        j=key(law,plan,t,m)
        if m=='CRA':
            s=np.array(sets[j]);cost=np.mean(costs[j])
        else:
            d,q,s=F[j][:,:sz];cost=448
            if sz==REPS:
                for cname,events in [('B',d),('G',q)]:
                    if plan=='G' and cname=='B':continue
                    hits=int(events.sum())
                    lo,hi=interval(hits,sz)
                    pu[law,plan,m,t,cname]=hits/sz
                    prows.append(dict(law=law,plan=plan,truth=t,method=m,test=cname,n=sz,hits=hits,rate=hits/sz,lo95=lo,hi95=hi))
        assert len(s)==sz
        y=1<<'HBG'.index(t)
        vals=[int(x.sum()) for x in [s==y,np.isin(s,[1,2,4])&(s!=y),np.isin(s,[3,5,6,7]),s==0,(s&y)==0]]
        assert sum(vals[:4])==sz
        counts[law,plan,t,m,sz]=vals
        rec=dict(law=law,plan=plan,truth=t,method=m,n=sz,mean_cost=cost)
        for nm,n in zip(['correct','wrong','ambiguous','empty','excluded'],vals):
            lo,hi=interval(n,sz)
            rec.update({nm:n,nm+'_rate':n/sz,nm+'_lo':lo,nm+'_hi':hi})
        srows.append(rec)
    for law in LAWS:
        for t in 'HBG':
            report(law,'FI',t,'CRA',PAIR)
            for plan in PLANS:
                for m in ('Z','Sign','Wilcoxon','NS'):
                    report(law,plan,t,m,REPS)
                    if m=='NS':report(law,plan,t,m,PAIR)
    write('confirmation.csv',prows);write('diagnosis.csv',srows)
    ptab=[];dtab=[];etab=[]
    for plan,(r,l,h) in PLANS.items():
        v=1/r+4/l+1/h if r else None
        vb=power(v,.4) if r else None
        vg=power(1/l+1/h,.3)
        dtab.append([plan,r,l,h,min(r,l//2,h),min(l,h),min(r,h),fmt(16/(448*v)) if r else '0',fmt(4/(448*(1/l+1/h))),fmt(4/(448*(1/h+1/r))) if r else '0'])
        for t,bound in [('B',vb),('G',vg)]:
            if bound is None:continue
            row=[plan,t,fmt(bound)]+[fmt(pu['gaussian',plan,m,t,t]) for m in ['Z','Sign','Wilcoxon','NS']]
            ptab.append(row)
            etab.append([plan,t,bound,*[pu['gaussian',plan,m,t,t] for m in ['Z','Sign','Wilcoxon','NS']]])
    write_tex('allocation',dtab);write_tex('power',ptab)
    write('gaussian.csv',[dict(zip(['plan','target','ceiling','Z','Sign','Wilcoxon','NS'],x)) for x in etab])
    names=['Gaussian',r'$t_5$','Exponential','Mixture']
    main=[];paired=[];design=[];diff=[]
    for i,law in enumerate(LAWS):
        for t in 'HBG':
            a=counts[law,'J3',t,'NS',REPS]
            main.append([names[i] if t=='H' else '',t,*a,fmt(a[0]/REPS)])
            base=np.array(sets[key(law,'FI',t,'CRA')]);y=1<<'HBG'.index(t)
            results=[]
            for plan,m in [('FI','CRA'),('FI','NS'),('J3','NS')]:
                tmp=counts[law,plan,t,m,PAIR]
                results.append('/'.join(map(str,tmp[:4])))
            paired.append([names[i] if t=='H' else '',t,*results,round(np.mean(costs[key(law,'FI',t,'CRA')]),1)])
            for p,u,r,s in [('J3','NS','FI','CRA'),('FI','NS','FI','CRA'),('J3','NS','FI','NS'),('J3','NS','J3','Wilcoxon'),('J3','NS','J3','Sign')]:
                n=PAIR if s=='CRA' else REPS
                left=F[key(law,p,t,u)][2,:n]
                right=base if s=='CRA' else F[key(law,r,t,s)][2,:n]
                delta=(left==y).astype(int)-(right==y)
                se=delta.std(ddof=1)/sqrt(n)
                diff.append(dict(law=law,truth=t,left=p+'_'+u,right=r+'_'+s,n=n,wins=sum(delta>0),losses=sum(delta<0),delta=delta.mean(),se=se))
    write('paired.csv',diff)
    for plan,m in [(p,'NS') for p in PLANS]+[('J3',x) for x in ['Z','Sign','Wilcoxon']]:
        v=np.array([[counts[l,plan,t,m,REPS] for t in 'HBG'] for l in LAWS]).mean(0)/REPS
        design.append([plan,m,*map(fmt,v[:,0]),fmt(v[0,1]),fmt(v[1:,1].mean()),*map(fmt,v.mean(0)[2:])])
    write_tex('joint',design);write_tex('primary',main);write_tex('matched',paired)
    write_tex('noise',[[names[i],t]+[fmt(pu[law,'J3',m,t,t]) for m in ['Z','Sign','Wilcoxon','NS']]+[fmt(max(pu[law,'J3','NS',u,t] for u in 'HBG' if u!=t))] for i,law in enumerate(LAWS) for t in 'BG'])
    for n in (80,112,75):
        assert critical(n,'Sign')[1][20]==int(binom.ppf(.95,n,.5))+1
    print('confirmed',len(srows),len(prows))

