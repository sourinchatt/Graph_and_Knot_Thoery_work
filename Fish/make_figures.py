"""Figures 1 and 2 of the paper (fish.pdf, configurations.pdf).  Floating point; illustrations only.
Needs numpy, scipy, matplotlib.  Usage: python3 make_figures.py [OUTPUT DIRECTORY]"""
import os, sys, csv
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.collections import LineCollection
from scipy.optimize import brentq
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=sys.argv[1] if len(sys.argv)>1 else '.'
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','CMU Serif','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'pdf.fonttype':42})
INK,GR,FILL,BL,OR='#222222','#777777','#d6e6f7','#1f5fa8','#c8501e'
def star(x,m):
    """sigma_m(x), the star with m leaves (m=np.inf: two crossing blocks R+, R-)"""
    z=0 if m==np.inf else 1/m; d=1+8*x*(2+z)
    if d<0: return -1
    q=(1+d**.5)/(2+z); p=1-q
    return (3*p*q*(q-p)+3*z*p*q*q-2*z*z*q**3)/48 if q<=1 else -1
def H(a):
    A=5*a+1; B=1+4*a-a*a; C=a*(1-a*a); b=(B-np.sqrt(B*B-4*A*C))/(2*A); c=1-a-b
    return (a*a-2*b*c)/8,(2*a**3+3*b*c*(c-b))/48,(a,b,c)
def Bc(u):
    p=((1+u)-np.sqrt(5*u*u-2*u+1))/2; s=1-2*u-p
    return (4*u*p-2*u*s+p*p)/8,(12*u*p*p-6*u*p*s+3*u*s*s-3*s*u*u+12*u*u*p+2*p**3)/48,(u,p,u,s)
pa=lambda x:brentq(lambda a:H(a)[0]-x,.41,.57); pu=lambda x:brentq(lambda u:Bc(u)[0]-x,.32,.4+1e-12)
eta=lambda x:H(pa(x))[1]; beta=lambda x:Bc(pu(x))[1]
TI=-(2**.5-1)/8; T={m:brentq(lambda x:star(x,m)-star(x,m+1),TI+1e-9,{2:.03}.get(m,0.)) for m in range(2,60)}
X1=brentq(lambda x:eta(x)-star(x,2),.0031,.0049); X2=brentq(lambda x:beta(x)-eta(x),.0234,.0291)
def Y(x):
    if x<=TI: return star(x,np.inf)
    if x<=X1: return max(star(x,m) for m in range(1,400))
    if x<=X2: return eta(x)
    if x<=.045: return beta(x)
    return (24*x-1+max(0,1-8*x)**1.5)/48
def figure1():
    x=np.unique(np.r_[np.linspace(-1/16,-.0615,80),np.linspace(-.0615,TI,60),np.linspace(TI,.125,900),list(T.values()),[X1,X2]]); y=np.array([Y(t) for t in x])
    s=np.sqrt(np.maximum(16*x-1,0)); lo=np.where(x>1/16,s*(3+s*s)/96,0)
    fig,ax=plt.subplots(2,1,figsize=(6.3,7.5),gridspec_kw=dict(height_ratios=[1.12,1],hspace=.27)); a=ax[0]
    for sg in (1,-1):
        a.fill_between(x,sg*lo,sg*y,color=FILL,lw=0); a.plot(x,sg*y,color=BL,lw=1.3); i=x>=1/16; a.plot(np.r_[1/16,x[i]],sg*np.r_[0,lo[i]],color=OR,lw=1.3)
    k=np.array([(int(r['v2'])/144,float(r['v3'])/1728) for r in csv.DictReader(open(os.path.join(HERE,'knots12.csv')))])
    a.scatter(np.r_[k[:,0],k[:,0]],np.r_[k[:,1],-k[:,1]],s=2.2,color=GR,lw=0,zorder=3)
    a.set_xlim(-.069,.134); a.set_ylim(-.046,.046); a.plot([1/8,1/8,-1/16],[1/24,-1/24,0],'o',ms=3.5,color=INK,zorder=5)
    a.annotate('$(\\frac{1}{8},\\frac{1}{24})$',(1/8,1/24),(-6,1),textcoords='offset points',ha='right',va='center'); a.annotate('$(\\frac{1}{8},-\\frac{1}{24})$',(1/8,-1/24),(-6,-1),textcoords='offset points',ha='right',va='center')
    a.annotate('$(-\\frac{1}{16},0)$',(-1/16,0),(-2,22),textcoords='offset points',ha='left'); a.text(.105,0,'gap',ha='center',va='center',color=INK)
    a.annotate('$y=Y(x)$',(-.02,.0068),(-.045,.021),ha='center',arrowprops=dict(arrowstyle='-',color=GR,lw=.6)); a.annotate('$y=Y_{\\min}(x)$',(.085,lo[np.searchsorted(x,.085)]),(.093,.0062),ha='left',color=INK,arrowprops=dict(arrowstyle='-',color=GR,lw=.6))
    a.set_xlabel('$x=\\lim v_2/n^2$'); a.set_ylabel('$y=\\lim v_3/n^3$')
    b=ax[1]; i=x<=.058; b.fill_between(x[i],0,y[i],color=FILL,lw=0); b.plot(x[i],y[i],color=BL,lw=1.4); b.set_xlim(-.0645,.0575); b.set_ylim(0,.017)
    for c in (TI,T[3],X1,X2,.045): b.plot([c,c],[0,Y(c)],color=GR,lw=.7,ls=(0,(3,2)))
    cx=[v for m,v in T.items()]+[X1,X2]; b.plot(cx,[Y(c) for c in cx],'o',ms=2.6,color=INK,zorder=5,mew=0)
    for c,t,h in ((-.0374,'pretzel knots\nwith $m\\geq 4$ equal\ncolumns',.0027),(-.0095,'pretzel knots\nwith $3$ equal\ncolumns',.0021),(.0151,'$T(2,k)\\,\\#$\n$C(2a,2b)$',.0021),(.0355,'$C(a_1,a_2,$\n$a_3,a_4)$',.0025),(.0513,'$C(2a,b)$',.0025)): b.text(c,h,t,ha='center',va='center',fontsize=8)
    b.annotate('$C(2a,2b)$',(-.0542,Y(-.0542)*.55),(-.0635,.0098),ha='left',fontsize=8,arrowprops=dict(arrowstyle='-',color=GR,lw=.6))
    for c,t,dx,dy in ((-.0570,'$\\sigma_\\infty$',-10,0),(-.0374,'$\\sigma_m$',0,4),(-.0150,'$\\sigma_3$',2,4),(.0165,'$\\eta$',-4,5),(.0355,'$\\beta$',-5,5),(.0505,'$\\rho$',-6,4)): b.annotate(t,(c,Y(c)),(dx,dy),textcoords='offset points',ha='center',va='bottom')
    b.set_xlabel('$x$'); b.set_ylabel('$Y(x)$')
    # inset: the three curves near t_2 and x_1 (true coordinates; tick labels show 10^3 x and 10^3 y)
    ins=b.inset_axes([.30,.60,.35,.37]); xi=np.linspace(.00385,.00435,400); c3=np.array([star(t,3) for t in xi]); c2=np.array([star(t,2) for t in xi]); ce=np.array([eta(t) for t in xi]); env=np.maximum(np.maximum(c3,c2),ce)
    for c in (c3,c2,ce): ins.plot(xi,c,color=GR,lw=.7,ls=(0,(3,2)))
    ins.plot(xi,env,color=BL,lw=1.4); ins.plot([T[2],X1],[Y(T[2]),Y(X1)],'o',ms=2.6,color=INK,zorder=5,mew=0)
    for xv,lab in ((T[2],'$t_2$'),(X1,'$x_1$')): ins.plot([xv]*2,[4.0755e-3,Y(xv)],color=GR,lw=.6); ins.text(xv,4.0735e-3,lab,ha='center',va='top',fontsize=8)
    ins.text(.00392,star(.00392,3)+1.2e-6,'$\\sigma_3$',fontsize=8,ha='center',va='bottom'); ins.text(.00409,star(.00409,2)+1.0e-6,'$\\sigma_2$',fontsize=8,ha='center',va='bottom'); ins.text(.00429,eta(.00429)+.6e-6,'$\\eta$',fontsize=8,ha='center',va='bottom')
    ins.set_xlim(.00385,.00435); ins.set_ylim(4.06e-3,4.14e-3); ins.tick_params(labelsize=6.5)
    ins.xaxis.set_major_formatter(FuncFormatter(lambda v,p:'%.1f'%(v*1e3))); ins.yaxis.set_major_formatter(FuncFormatter(lambda v,p:'%.2f'%(v*1e3)))
    ins.set_xlabel('$10^3x$',fontsize=7,labelpad=1); ins.set_ylabel('$10^3\\,Y$',fontsize=7,labelpad=1); b.indicate_inset_zoom(ins,edgecolor=GR,lw=.5,alpha=.8)
    for q in ax: q.spines[['top','right']].set_visible(False); q.tick_params(labelsize=8)
    fig.savefig(os.path.join(OUT,'fish.pdf'),bbox_inches='tight',pad_inches=.03); plt.close(fig)
def band(order,blocks,N=64):
    """order: cyclic sequence of block indices, each twice; blocks: (mass, sign, type).  Returns the chords with their signs."""
    pos=0; iv={}
    for k in order: w=blocks[k][0]/2; iv.setdefault(k,[]).append((pos,w)); pos+=w
    assert abs(pos-1)<1e-9; segs=[]; P=lambda t:np.array([np.cos(2*np.pi*(t+.25)),np.sin(2*np.pi*(t+.25))])
    for k,(m,sg,ty) in enumerate(blocks):
        n=max(2,int(round(N*m))); (a,w),(b,_)=iv[k]
        for i in range(n): f=(i+.5)/n; segs.append((P(a+f*w),P(b+(f if ty=='P' else 1-f)*w),sg))
    return segs
def figure2():
    z=1/4; x4=-.0289; q4=(1+(1+8*x4*(2+z))**.5)/(2+z); q3=6/7; x2=(T[2]+X1)/2; q2=(1+(1+8*x2*2.5)**.5)/2.5; qi=(1+(1-16*.055)**.5)/2; he=H(pa(.015))[2]; be=Bc(pu(.035))[2]; r=(1-8*.08)**.5; s=(16*.08-1)**.5
    leaves=lambda q,m:[(1-q,1,'R')]+[(q/m,-1,'P')]*m; so=lambda m:[0]+list(range(1,m+1))+[0]+list(range(m,0,-1))
    C=[('$\\sigma_\\infty$','$x=-0.055$',[0,1,0,1],[(1-qi,1,'R'),(qi,-1,'R')]),('$\\sigma_4$','$x=-0.0289$',so(4),leaves(q4,4)),('$\\sigma_3$','$x=0$',so(3),leaves(q3,3)),('$\\sigma_2$','$x=0.0041$',so(2),leaves(q2,2)),
       ('$\\eta$','$x=0.015$',[0,0,1,2,1,2],[(he[0],1,'P'),(he[1],1,'R'),(he[2],-1,'R')]),('$\\beta$','$x=0.035$',[0,1,0,2,1,3,2,3],[(be[0],1,'R'),(be[1],1,'P'),(be[2],1,'R'),(be[3],-1,'R')]),('$\\rho$','$x=0.08$',[0,1,0,1],[(1-r,1,'P'),(r,1,'R')]),('$Y_{\\min}$','$x=0.08$',[0,0,1,1],[((1+s)/2,1,'P'),((1-s)/2,-1,'P')])]
    fig,ax=plt.subplots(2,4,figsize=(6.3,3.75),gridspec_kw=dict(hspace=.28,wspace=.08))
    for a,(t,xl,order,bl) in zip(ax.flat,C):
        S=band(order,bl)
        for sg,col in ((1,BL),(-1,OR)): a.add_collection(LineCollection([(p,q) for p,q,e in S if e==sg],colors=col,linewidths=.55))
        a.add_patch(plt.Circle((0,0),1,fill=False,color=INK,lw=.8)); a.set_xlim(-1.06,1.06); a.set_ylim(-1.06,1.06); a.set_aspect('equal'); a.axis('off'); a.text(0,-1.16,t+',  '+xl,ha='center',va='top',fontsize=8.5,color=INK)
    fig.savefig(os.path.join(OUT,'configurations.pdf'),bbox_inches='tight',pad_inches=.03); plt.close(fig)
if __name__=='__main__': figure1(); figure2()
