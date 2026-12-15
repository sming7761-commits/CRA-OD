"""Vector figures for CRA-OD. Read frozen tables and analytic bounds only."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle
from scipy.special import ndtr
from bounds import Z,pars,aligned

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'paper'/'figures'
OUT.mkdir(exist_ok=True)
NAVY='#17354c'; BLUE='#2e67a2'; GREEN='#087f76'; RED='#ba5040'; PURPLE='#725698'
MUTED='#52677a'; LINE='#ccd7e1'; PALE='#eef2f6'; ORANGE='#b56b14'
plt.rcParams.update({'font.size':8.5,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,'axes.edgecolor':MUTED,
'text.color':NAVY,'axes.labelcolor':NAVY,'xtick.color':MUTED,'ytick.color':MUTED,'xtick.labelsize':8,
'ytick.labelsize':8,'legend.frameon':False,'axes.titlesize':9.3,'axes.titleweight':'bold',
'pdf.fonttype':42,'figure.figsize':(6.36,2.65),'lines.linewidth':1.65,'legend.fontsize':8})
def save(fig,n):
    fig.savefig(OUT/f'Figure{n}.pdf')
    fig.savefig(OUT/f'Figure{n}.svg')
    fig.savefig(OUT/f'Figure{n}.png',dpi=600)
    if (ROOT/'.cache').is_dir():
        fig.savefig(ROOT/'.cache'/f'od-fig{n}.png',dpi=145)
    plt.close(fig)
def rows(name):
    with (ROOT/'results'/(name+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def frame(a,title,axis='y'):
    a.set_axisbelow(True)
    a.grid(axis=axis,color='#e2e9ee',lw=.6)
    a.set_title(title,loc='left',pad=8)
    a.tick_params(length=2.6)

from matplotlib.patches import ConnectionPatch, Polygon
B,T,O,V,R,K,L='#3D73A8','#258B82','#D59A42','#8871AD','#C66C61','#344354','#D6DEE6'
meas=[B,T,V]
cls=[V,B,T]
plt.rcParams.update({'svg.fonttype':'none','font.size':8,'axes.labelsize':8,'axes.titlesize':8.7,'xtick.labelsize':7.4,'ytick.labelsize':7.4})
def canvas(h):
    f=plt.figure(figsize=(6.36,h*6.36/160))
    a=f.add_axes([0,0,1,1],xlim=(0,160),ylim=(h,0))
    a.axis('off')
    return f,a
def tx(a,x,y,s,c=NAVY,z=8,ha='left',bold=False):
    a.text(x,y,s,va='center',ha=ha,color=c,fontsize=z,weight='bold' if bold else 'normal')
def head(a,x,y,s):tx(a,x,y,s,NAVY,9,'left',True)
def line(a,x,y,X,Y,c=L,w=.75,ls='-'):a.plot([x,X],[y,Y],color=c,lw=w,ls=ls)
def arrow(a,x,y,X,Y,c=K):a.add_patch(FancyArrowPatch((x,y),(X,Y),color=c,arrowstyle='-|>',mutation_scale=8,lw=.85,shrinkA=0,shrinkB=0))
def tag(a,x,y,s,c,r=2.25):
    a.add_patch(Circle((x,y),r,color=c,lw=0))
    tx(a,x,y,s,'white',7.3,'center',True)
def strip(a,x,y,w,parts,txt=False):
    for n,c in zip(parts,meas):
        if n:
            a.add_patch(Rectangle((x,y-2.5),w*n,5,fc=c,ec='white',lw=.4))
            if txt:tx(a,x+w*n/2,y,str(round(448*n)), 'white',7.5,'center',True)
            x+=w*n
def key(a,x,y):
    for dx,c,s in zip([0,27,45],meas,['Reference','Low','High']):
        a.scatter(x+dx,y,c=c,s=22,marker='s')
        tx(a,x+dx+2.6,y,s,z=7.4)
def model():
    f,a=canvas(138)
    head(a,1,4,'a   Physical fault model')
    head(a,82,4,'b   Two input levels')
    line(a,79,1,79,55);line(a,1,57,159,57)
    # Observation equation. The sensor is schematic.
    a.plot([2,4,4,11,11,18,18,20],[29,29,25,25,20,20,29,29],c=T,lw=1.2)
    tx(a,7,21,'1',T,7);tx(a,14,16,'2',T,7)
    tx(a,9,34,'Input $u$',ha='center')
    arrow(a,20,25,24,25)
    a.add_patch(Circle((31,25),6.7,fc='white',ec=K))
    th=np.linspace(0,np.pi,60)
    a.plot(31+4.8*np.cos(th),26-4.8*np.sin(th),color=B,lw=1)
    line(a,31,26,34,22,K,1.2);a.scatter(31,26,c=K,s=7)
    tx(a,31,36,'Nominal $f(u)$',ha='center')
    arrow(a,38,25,43,25);tag(a,46,25,'+',K,2.9)
    tx(a,46,11,r'$\delta_j(u)$',NAVY,9,'center');arrow(a,46,14,46,21.8)
    arrow(a,49,25,55,25);tag(a,58,25,'+',K,2.9)
    arrow(a,58,35,58,28.2);tx(a,58,38,r'$\varepsilon$',NAVY,10,'center')
    arrow(a,61,25,71,25);tx(a,73,25,'$y$',z=10)
    for x,c,lab,s in zip([2,27,50],cls,['Healthy','Bias','Gain loss'],['0',r'$-a$',r'$-gu$']):
        line(a,x,42,x+21,42,c,1.55);tx(a,x,46,lab,c,7.8,bold=True);tx(a,x,52,s,z=9)
    ax=f.add_axes([.602,.668,.37,.24])
    ax.set(xlim=(.83,2.45),ylim=(-.735,.1),xticks=[1,2],yticks=[0,-.3,-.6],ylabel='Residual shift')
    ax.set_xticklabels(['Low  (1)','High  (2)'])
    ax.grid(axis='y',color=L,lw=.55)
    for i,(y,c,m,s) in enumerate(zip([[0,0],[-.3,-.3],[-.3,-.6]],cls,['o','s','^'],['Health','Bias','Gain'])):
        ax.plot([1,2],y,marker=m,ms=5,color=c,lw=1.7)
        tx(ax,2.06,y[1],s,c,7.6,bold=True)
    ax.scatter(1,-.3,s=92,facecolor='none',edgecolor=O,zorder=5)
    ax.annotate('Coincide',xy=(1,-.345),xytext=(.94,-.54),arrowprops=dict(arrowstyle='-',color=K,lw=.75),fontsize=7.6)
    tx(a,122,10,r'Illustration: $a=g=0.30$',MUTED,7.6,'center')
    head(a,1,62,'c   Contrast means')
    head(a,82,62,'d   Aligned Gaussian experiment')
    tx(a,1,69,r'$X=\bar R-2\bar L+\bar H$       $Y=\bar L-\bar H$',z=8.6)
    tx(a,82,69,r'$r=112$     $T=336$     $\alpha=0.05$',z=8.6)
    ax=f.add_axes([.085,.128,.382,.326])
    ax.set(xlim=(-.33,2.12),ylim=(-.24,1.16),xticks=[0,.5,1,1.5,2],yticks=[0,.5,1],xlabel='$X$',ylabel='$Y$')
    ax.axvline(0,c=L,lw=.8);ax.axhline(0,c=L,lw=.8)
    ax.plot([.15,2],[0,0],color=B,lw=2.5,marker='|',ms=8)
    ax.plot([0,0],[.15,1],color=T,lw=2.5,marker='_',ms=8)
    r,l,h=149,150,149
    cov=np.array([[1/r+4/l+1/h,-2/l-1/h],[-2/l-1/h,1/l+1/h]])
    phase=np.linspace(0,2*np.pi,240)
    ell=np.sqrt(2*np.log(2))*np.linalg.cholesky(cov)@np.array([np.cos(phase),np.sin(phase)])
    for (x,y),c,m in zip([(0,0),(.4,0),(0,.3)],cls,'os^'):
        ax.plot(ell[0]+x,ell[1]+y,c=c,lw=.9)
        ax.scatter(x,y,c=c,marker=m,s=26,edgecolor='white',lw=.6,zorder=4)
    tx(ax,.1,.88,'Gain  $(0,g)$',T,8)
    tx(ax,1.03,.14,'Bias  $(a,0)$',B,8)
    ax.annotate('Health',xy=(-.02,.02),xytext=(.62,.5),color=PURPLE,arrowprops=dict(arrowstyle='-',lw=.65,color=V))
    tx(a,39,134,'J3  ·  50% probability contours',MUTED,7.5,'center')
    ax=f.add_axes([.59,.128,.389,.326])
    p,q,s,t,h0,_=pars(112,.05)
    x=np.linspace(-5,8,901); y=(p*x+s*(s-Z))/q
    ax.set(xlim=(-5,8),ylim=(-2.1,9.8),xticks=[-4,0,4,8],yticks=[0,3,6,9],xlabel='$X_0$',ylabel='$Y_0$')
    ax.axhspan(Z,10,color='#e2f3ed');ax.fill_between(x,-3,y,color='#e2edf8')
    ax.fill_between(x,Z,y,where=y>Z,color='#f7ce89',interpolate=True)
    ax.axhline(Z,color=T,lw=1,ls='--');ax.plot(x,y,c=B,lw=1,ls='--')
    ax.plot(np.sqrt(112)*(np.array([.15,2])-.4),[0,0],color=B,lw=2)
    g=np.array([.15,1.])
    ax.plot(np.sqrt(112)*(1.5*g-.4),np.sqrt(336)*g/2,color=T,lw=2)
    for xx,yy,c,m in [(-.4*np.sqrt(112),0,V,'o'),(0,0,B,'s'),(h0,t,T,'^')]:
        ax.scatter(xx,yy,color=c,s=27,marker=m,edgecolor='white',lw=.6,zorder=5)
    tx(ax,-4.45,8.3,'Gain only',T,7.5,bold=True)
    tx(ax,3,-1.1,'Bias only',B,7.5,bold=True)
    ax.annotate('Both',xy=(6.7,3.72),xytext=(4.8,6.6),color=K,weight='bold',arrowprops=dict(arrowstyle='->',color=K,lw=.8))
    tx(a,122,134,'Fixed midpoint  ·  Simple-pair tests',MUTED,7.5,'center')
    save(f,1)

def schema():
    f,a=canvas(76)
    head(a,1,4,'a   J3 allocation');head(a,56,4,'b   Matched blocks')
    head(a,116,4,'c   Signed ranks')
    for x in [52,112]:line(a,x,1,x,36)
    strip(a,1,13,48,[149/448,150/448,149/448],True)
    for j,(v,title) in enumerate(zip('RLH',['Healthy reference','Low input','High input'])):
        tag(a,4,21+j*6.4,v,meas[j]);tx(a,9,21+j*6.4,title,z=7.7)
    for i,(k,terms) in enumerate(zip('DQP',['RHLL','LH','RH'])):
        y=13+8*i
        for j,v in enumerate(terms):
            x=59+9*j
            if j:tx(a,x-4.5,y,'+' if j==1 and i==0 else '−',ha='center')
            tag(a,x,y,v,meas['RLH'.index(v)],2.52)
        arrow(a,x+3.4,y,96,y);tag(a,99,y,k,K)
        tx(a,104,y,str([75,149,149][i]),z=7.2)
    tx(a,56,35,r'$U-V\ \sim\ V-U$  (noise)',z=7.6)
    for j,k in enumerate([-3,1,5,-2,4]):
        tag(a,119+j*9,13,f'{k:+d}',T if k>0 else R,3.15)
    tx(a,137,22,r'$W^+=w_1+w_5+w_4$',ha='center')
    tx(a,137,31,r'$T_\beta=\mathbf{1}\{W^+\geq c_\beta\}$',ha='center')
    line(a,1,40,159,40);arrow(a,67,59,84,59)
    head(a,1,46,'d   Class removal');head(a,90,46,'e   Surviving set')
    for i,(k,rule) in enumerate(zip('HBG',[r'$T_\alpha(P)$',r'$T_{\alpha/2}(Q)\ \vee\ T_{\alpha/2}(a_0-P)$',r'$T_{\alpha/2}(D)\ \vee\ T_{\alpha/2}(2g_0-P)$'])):
        y=54+i*8
        tag(a,4,y,k,cls[i]);tx(a,11,y,rule,z=8.6)
        tag(a,94+7*i,56,k,cls[i],2.55)
    line(a,105.7,58.3,110.3,53.7,K,1.3);line(a,105.7,53.7,110.3,58.3,K,1.3)
    arrow(a,113,56,120,56);tx(a,122,56,r'$S=\{\mathsf{H},\mathsf{B}\}$',z=9)
    tx(a,90,65,'Single label   /   Ambiguous   /   Empty',z=7.6)
    tx(a,90,72,r'$\Pr_j(j\notin S)\leq\alpha$  at the fixed deadline')
    save(f,2)
def inner(a):
    _,_,s,t,_,_=pars(112,.05);u,v=100*ndtr(np.array([s,t])-Z)
    d={row['truth']:float(row['correct'])*100 for row in rows('gaussian_joint') if row['plan']=='B'}
    xx=[0,u,d['B'],0];yy=[0,0,d['G'],v]
    a.fill(xx,yy,color='#c7e8df')
    a.plot(xx[1:],yy[1:],color=T,marker='o',ms=3,lw=1.3)
    a.plot([0,u,u],[v,v,0],color=K,lw=.8,ls='--')
    a.plot(u,v,'x',color=RED,ms=5)
    a.set(xlim=(0,74),ylim=(0,94))
    return u,v
def budget():
    f,a=canvas(98)
    head(a,1,4,'a   Confirmation power');head(a,84,4,'b   Optimal allocation')
    head(a,1,51,'c   Resource competition')
    key(a,90,13)
    r=np.arange(448);n=448-r
    for i,(l,b,w,h) in enumerate([(13,60,60,28),(13,11,141,31)]):
        ax=f.add_axes([l/160,b/98,w/160,h/98])
        frame(ax,'');ax.axvspan(0,56,fc=PALE,zorder=-2)
        ax.set(ylim=(0,112),xlim=(-4,448),xticks=[0,56,112,224,336,448],yticks=[0,50,100],xlabel='Reference count  $r$',ylabel=['Power (%)','Efficiency (%)'][i])
        for j,(c,m,ls,start,peak,sig,eff) in enumerate(zip(cls,'os^',['-','--','-.'],[0,56,0],[224,112,0],[.15*np.sqrt(r*n/448),.4*np.sqrt(r*n/(448+8*r)),.15*np.sqrt(n)],[4*r*n/448**2,16*r*n/(448*(448+8*r)),n/448])):
            y=100*(eff if i else ndtr(sig-Z))
            ax.plot(r[start:],y[start:],ls,color=c,lw=1.5,marker=m,markevery=[peak-start],ms=5,mec='white',mew=.5,clip_on=False,label=['Health','Bias','Gain loss'][j])
            if not i:ax.annotate(f'{y[peak]:.2f}%',(peak,y[peak]),xytext=[(1,-12),(-4,-12),(5,2)][j],textcoords='offset points',color=c,weight='bold',fontsize=7.3)
    ax.legend(loc='lower left',bbox_to_anchor=(.4,1.0),ncol=3,handlelength=2.2,columnspacing=1.2)
    ax.annotate('7/8',(56,87.5),xytext=(19,62),fontsize=8,arrowprops=dict(color=K,lw=.7,arrowstyle='->'))
    for j,(lab,part,s) in enumerate(zip(['Health','Bias','Gain loss'],[(.5,0,.5),(.25,.5,.25),(0,.5,.5)],['1/2','1/4','0'])):
        y=23+9*j;tx(a,84,y,lab,cls[j],7.6,'left',True);strip(a,103,y,43,part,True);tx(a,153,y,s,ha='center')
    tx(a,153,17,'$r/M$',ha='center')
    save(f,3)
def region():
    f=plt.figure(figsize=(6.36,2.95))
    a=f.add_axes([.087,.21,.36,.63]);b=f.add_axes([.58,.21,.325,.63])
    frame(a,'a   Power region');frame(b,'b   Corner in deficit units')
    u,v=inner(a)
    a.set(xlabel='Bias power (%)',ylabel='Gain power (%)')
    tx(a,10,29,'Attainable',T,8.3,bold=True)
    a.text(64,56,'Unresolved',rotation=90,fontsize=7.4,ha='center',color=K)
    b.yaxis.tick_right();b.yaxis.set_label_position('right');b.set_yticks(range(5))
    a.annotate('Joint Z',(51.23,73.57),xytext=(20,54),arrowprops=dict(arrowstyle='->',lw=.7,color=K),fontsize=8)
    a.add_patch(Rectangle((u-3,v-4),5,6,ec=R,fc='none',lw=1))
    for y,end in [(v+2,1),(v-4,0)]:
        f.add_artist(ConnectionPatch((u+2,y),(0,end),coordsA=a.transData,coordsB=b.transAxes,color=R,lw=.65,ls=(0,(3,3)),zorder=3))
    x=np.linspace(0,1.9,601)
    low=np.maximum(0,np.max([aligned(112,v)[0]*1e4-v*x for v in np.r_[1.,np.geomspace(.005,150,61)]],axis=0))
    b.fill_between(x,0,low,color='#f6d7ce')
    b.plot(x,low,color=R)
    b.plot(x,aligned(112)[0]*1e4-x,'--',color=K,lw=1.1)
    b.set(xlim=(0,1.9),ylim=(0,4),xticks=[0,.5,1,1.5],xlabel='Bias deficit (bp)',ylabel='Gain deficit (bp)')
    tx(b,.93,3.18,'Unresolved',K,7.7)
    tx(b,.04,.39,'Excluded',RED,7.4,bold=True)
    b.annotate('Sum bound\n1.237 bp',(.94,.297),xytext=(1.12,1.35),fontsize=7.6,arrowprops=dict(arrowstyle='->',color=K,lw=.7))
    save(f,4)
def single():
    f,a=canvas(93)
    data=rows('gaussian')
    for j,k in enumerate('BG'):
        left=1+j*81;head(a,left,4,['a   Bias','b   Gain loss'][j])
        tx(a,left+46,4,'Gap (pp)',MUTED,7.7)
        for x,t in zip([0,12,26,39,52,67],['ID','Limit %','Z','Sign','Wilc.','NS']):
            tx(a,left+x,13,t,K,7.6,'left' if x==0 else 'center',True)
        for i,plan in enumerate(['FI','B','G','J2','J3','JG']):
            y=21+i*9.7
            tx(a,left,y,plan,K,8,'left',True);line(a,left,y-4.85,left+74,y-4.85,L,.5)
            d=next((v for v in data if v['target']==k and v['plan']==plan),None)
            if not d:
                tx(a,left+12,y,'No reference readings',MUTED,7.3);continue
            u=float(d['ceiling'])*100
            tx(a,left+12,y,f'{u:.2f}',NAVY,7.6,'center')
            for x,col in zip([26,39,52,67],['Z','Sign','Wilcoxon','NS']):
                v=u-100*float(d[col])
                fc=plt.cm.Blues(.07+.85*max(v,0)/34) if v>=0 else '#f8e1bb'
                a.add_patch(Rectangle((left+x-6.25,y-4.3),12.5,8.6,fc=fc,ec='none'))
                tx(a,left+x,y,f'{v:.2f}'.replace('-','−'),'white' if v>21 else NAVY,7.4,'center')
    line(a,79.4,1,79.4,74)
    a.add_patch(Rectangle((1,80),4,4,fc='#f8e1bb'))
    tx(a,7,82,'Estimate above limit',K,7.6)
    tx(a,59,82,'Limit minus estimated power',K,7.6)
    for i in range(100):a.add_patch(Rectangle((106+i*.48,80),.51,4,fc=plt.cm.Blues(.07+.85*i/99)))
    for n in [0,10,20,30,34]:tx(a,106+48*n/34,88,str(n),K,7.2,'center')
    save(f,5)
def matched():
    f,a=canvas(108)
    data=[v for v in rows('diagnosis') if v['n']=='256']
    head(a,1,4,'a   Outcomes across 3,072 matched cases')
    for x,c,t in zip([1,33,65,102],[T,R,L,K],['Correct','Wrong','Ambiguous','Empty']):
        a.add_patch(Rectangle((x,9),4,3.8,color=c));tx(a,x+6,11,t,K,7.6)
    for x,s in zip([112,130,149],['Correct','Wrong','Empty']):tx(a,x,17,s,K,7.4,'center',True)
    head(a,1,51,'b   Correct singletons (%)');head(a,96,51,'c   Mean readings')
    ax=f.add_axes([.09,.105,.445,.346]);frame(ax,'')
    ax.set(xlim=(-.5,2.5),ylim=(0,99),xticks=range(3),xticklabels=['Healthy','Weak bias','Weak gain'],yticks=[0,40,80])
    for i,(plan,m,name,c) in enumerate([('FI','CRA','CRA-FI',K),('FI','NS','FI–NS',B),('J3','NS','J3–NS',V)]):
        d=[v for v in data if (v['plan'],v['method'])==(plan,m)]
        assert len(d)==12
        y=23+i*8;tx(a,1,y,name,c,7.9,'left',True)
        n=[sum(int(v[s]) for v in d) for s in ['correct','wrong','ambiguous','empty']]
        assert sum(n)==3072
        x=21
        for val,fc in zip(n,[T,R,L,K]):
            w=val*82/3072
            a.add_patch(Rectangle((x,y-2.8),w,5.6,color=fc,lw=0))
            if fc==L:tx(a,x+w/2,y,f'{val/30.72:.2f}%',K,7.5,'center')
            x+=w
        for xx,t in zip([112,130,149],[f'{n[0]/30.72:.2f}%',f'{n[1]/30.72:.2f}%',str(n[3])]):tx(a,xx,y,t,ha='center',z=7.6)
        rates=[sum(int(v['correct']) for v in d if v['truth']==s)/10.24 for s in 'HBG']
        bars=ax.bar(np.arange(3)+(i-1)*.292,rates,.265,color=c)
        ax.bar_label(bars,fmt='%.1f',fontsize=6.9,padding=1,color=c)
        y=62+i*9;tx(a,96,y,name,c,7.5,'left',True)
        cost=np.mean([float(v['mean_cost']) for v in d])
        line(a,115,y,145,y,L,4);line(a,115,y,115+30*cost/448,y,c,4)
        tx(a,159,y,f'{cost:.1f}',c,7.4,'right',True)
    line(a,1,45,159,45);line(a,92,49,92,105)
    tx(a,96,90,'Correct weak-fault calls',K,7.6,bold=True)
    for j,c in enumerate([K,B,V]):
        dataj=ax.containers[j]
        v=sum(round(b.get_height()*10.24) for b in list(dataj)[1:])
        tx(a,96+j*22,98,f'{v/20.48:.1f}%',c,8,'left',True)
    save(f,6)
if __name__=='__main__':
    model();schema();budget();region();single();matched()
