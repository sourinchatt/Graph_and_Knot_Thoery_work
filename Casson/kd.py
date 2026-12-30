"""Knot diagrams from plane polygons: Gauss data, PV formulas for v2,v3, Jones via Kauffman bracket."""
import numpy as np, itertools
from collections import defaultdict
from curves import gauss as curve_gauss

def tangent(P,x):
    i=int(np.floor(x))%len(P); return P[(i+1)%len(P)]-P[i]

def diagram(P, over_first):
    """P polygon; over_first: array of bools per crossing (True: first passage is over).
    Returns list of crossings dict and passage sequence."""
    X=curve_gauss(P); n=len(X)
    cr=[]
    for k,(s,t,tau) in enumerate(X):
        Ts,Tt=tangent(P,s),tangent(P,t)
        o,u=(s,t) if over_first[k] else (t,s)
        To,Tu=(Ts,Tt) if over_first[k] else (Tt,Ts)
        eps=1 if To[0]*Tu[1]-To[1]*Tu[0]>0 else -1
        cr.append(dict(s=s,t=t,tau=tau,o=o,u=u,eps=eps,d=1 if over_first[k] else -1))
    # passage order
    pas=sorted([(c['s'],k) for k,c in enumerate(cr)]+[(c['t'],k) for k,c in enumerate(cr)])
    pos={}
    for i,(x,k) in enumerate(pas): pos.setdefault(k,[]).append(i)
    for k,c in enumerate(cr):
        c['ps'],c['pt']=pos[k]          # first, second passage index
        c['po'],c['pu']=(c['ps'],c['pt']) if c['d']==1 else (c['pt'],c['ps'])
    return cr

def v2_pv(cr):
    # sum over a->b (s_a<s_b<t_a<t_b) with a ascending (first passage under, d=-1) and b descending (d=+1)
    tot=0
    for a in cr:
        if a['d']!=-1: continue
        for b in cr:
            if b['d']==1 and a['ps']<b['ps']<a['pt']<b['pt']: tot+=a['eps']*b['eps']
    return tot

def v3_pv(cr):
    """Polyak-Viro unbased formula (as in pyknotid): 1/2 <T1> + <T2>; arrows tail=over, head=under."""
    n=len(cr); L=2*n; used=set(); s1=0; s2=0
    for i1 in range(n):
        a1s,a1e=cr[i1]['po'],cr[i1]['pu']; a1e=(a1e-a1s)%L
        for i2 in range(n):
            a2s=(cr[i2]['po']-a1s)%L; a2e=(cr[i2]['pu']-a1s)%L
            for i3 in range(n):
                a3s=(cr[i3]['po']-a1s)%L; a3e=(cr[i3]['pu']-a1s)%L
                key=tuple(sorted((i1,i2,i3)))
                if len(set(key))<3 or key in used: continue
                if a2s<a1e and a3e<a1e and a3e>a2s and a3s>a1e and a2e>a3s:
                    s1+=cr[i1]['eps']*cr[i2]['eps']*cr[i3]['eps']; used.add(key)
                if a2e<a1e and a3s<a1e and a3s>a2e and a2s>a1e and a3e>a2s:
                    s2+=cr[i1]['eps']*cr[i2]['eps']*cr[i3]['eps']; used.add(key)
    return s1/2+s2

def jones_vs(cr):
    """v2,v3 from the Jones polynomial computed by the Kauffman bracket state sum."""
    n=len(cr); L=2*n
    PD=[]
    for c in cr:
        iu,ou=(c['pu']-1)%L,c['pu']; io,oo=(c['po']-1)%L,c['po']
        PD.append((iu,oo,ou,io) if c['eps']==1 else (iu,io,ou,oo))
    cnt=defaultdict(int)
    for st in range(1<<n):
        par=list(range(L))
        def f(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        def un(x,y): par[f(x)]=f(y)
        na=0
        for k,(a,b,c_,d) in enumerate(PD):
            if st>>k&1: un(a,b); un(c_,d); na+=1
            else: un(a,d); un(b,c_)
        loops=len({f(x) for x in range(L)})
        cnt[(na,loops)]+=1
    # bracket as poly in A: sum A^(na-nb) * (-A^2-A^-2)^(loops-1)
    br=defaultdict(int)
    for (na,loops),m in cnt.items():
        base={na-(n-na):m}
        for _ in range(loops-1):
            nb=defaultdict(int)
            for e,cf in base.items(): nb[e+2]-=cf; nb[e-2]-=cf
            base=nb
        for e,cf in base.items(): br[e]+=cf
    w=sum(c['eps'] for c in cr)
    # f(A)=(-A^3)^(-w) <D>
    fA={e-3*w:cf*(-1)**w for e,cf in br.items() if cf}
    # t = A^-4  -> exponent of t = -e/4
    V={}
    for e,cf in fA.items():
        assert e%4==0, e
        V[-e//4]=cf
    V2=sum(cf*k*(k-1) for k,cf in V.items()); V3=sum(cf*k*(k-1)*(k-2) for k,cf in V.items())
    return -V2/6, -(V3+3*V2)/36, V

def Eeps_Etau(cr):
    n=len(cr); Ee=0; Et=0
    for i in range(n):
        for j in range(i+1,n):
            a,b=cr[i],cr[j]
            if (a['ps']<b['ps']<a['pt']<b['pt']) or (b['ps']<a['ps']<b['pt']<a['pt']):
                Ee+=a['eps']*b['eps']; Et+=a['tau']*b['tau']
    return Ee,Et
