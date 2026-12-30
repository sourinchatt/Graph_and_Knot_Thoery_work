"""Numerical audit of the lemmas on all kernels c<=5 (sample for c=6) with random lengths."""
import numpy as np, networkx as nx, pickle, sys, time
from asym import fast
from kenum import from_canon
from kern import degs
def structure(nv,E):
    d=degs(nv,E); mult={}
    for i,(u,v) in enumerate(E): mult.setdefault((min(u,v),max(u,v)),[]).append(i)
    G=nx.Graph(); G.add_nodes_from(range(nv)); G.add_edges_from(k for k in mult if k[0]!=k[1])
    loops=[i for i,(u,v) in enumerate(E) if u==v]
    br=[mult[tuple(sorted(e))][0] for e in nx.bridges(G) if len(mult[tuple(sorted(e))])==1]
    blocks=[]
    for comp in nx.biconnected_component_edges(G):
        es=[i for e in comp for i in mult[tuple(sorted(e))]]
        if len(es)>=2: blocks.append((sorted({x for e in comp for x in e}),es))
    G2=nx.Graph(); G2.add_nodes_from(range(nv)); G2.add_edges_from((E[i] for i in range(len(E)) if i not in br and i not in loops))
    comps=[sorted(c) for c in nx.connected_components(G2)]
    return d,loops,br,blocks,comps
def reach(nv,E,start,forbidden):
    """edges reachable from vertex start without using edges in forbidden"""
    seen={start}; st=[start]; got=set()
    while st:
        a=st.pop()
        for i,(u,v) in enumerate(E):
            if i in forbidden or a not in (u,v): continue
            got.add(i); b=v if a==u else u
            if b not in seen: seen.add(b); st.append(b)
    return got
def audit(nv,E,l,pre):
    d,loops,br,blocks,comps,far,att=pre
    l=np.asarray(l,float); m=l.sum(); x=l/m; r=[.5-1/k for k in d]; c=len(E)-nv+1
    Dloc=-1.5*sum(l[i] for i in br); info=[]
    for K in comps:
        Kset=set(K); lo=[i for i in loops if E[i][0] in Kset]; legs=[(v,i) for i in br for v in E[i] if v in Kset]
        bl=[B for B in blocks if B[0][0] in Kset and B[0][1] in Kset]
        k=len(legs); cK=len(lo)+sum(len(B[1]) for B in bl)-len(K)+1
        y={(v,i):sum(l[j] for j in far[(v,i)]) for v,i in legs}
        if len(K)==1 and d[K[0]]==3 and len(lo)==1:
            a=l[lo[0]]; Dloc-=(m-2*a)**2/(8*m); info.append(('S',1,k,a,None)); continue
        S=0
        for v in K:
            b=sum(1 for w,i in legs if w==v); lv=sum(1 for i in lo if E[i][0]==v)
            dBs=[sum((E[i][0]==v)+(E[i][1]==v) for i in B[1]) for B in bl if v in B[0]]
            S+=(b+(d[v]-2)*(lv+sum(q-2 for q in dBs)/2))/(4*d[v])
        for bi,B in enumerate(blocks):
            if B not in bl: continue
            Q=sum(x[i]**2 for i in B[1])+sum(sum(x[j] for j in att[(bi,v)])**2 for v in B[0])
            S+=Q/2*sum(r[v] for v in B[0])+sum(x[i] for i in B[1])/2
        S+=sum(x[i] for i in lo)/4
        Dloc+=m*(k-2)/8-m*(S-.25)-sum(2*r[v]*(m-2*y[(v,i)])**2/(4*m) for v,i in legs)
        typ='O'
        if len(K)==1 and not lo: typ='T'
        elif len(K)==1 and d[K[0]]==4 and len(lo)==1 and k==2: typ='Q'
        elif len(K)==2 and not lo and all(d[v]==3 for v in K) and k==2: typ='D'
        info.append((typ,cK,k,S,sorted(y.values())))
    return Dloc,info,m,c
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0); reps=int(sys.argv[1]); t=time.time()
    worst=1e9; eq=0; sO1=1e9; sO=1e9; s0=1e9; tight=1e9; space=1e9; n=0; e3=1e9
    for c in (3,4,5,6):
        Ks=pickle.load(open('kern%d.pkl'%c,'rb'))
        if c==6: Ks=[Ks[i] for i in rng.choice(len(Ks),1500,replace=False)]
        for f in Ks:
            nv,E=from_canon(f); R,h,A=fast(nv,E); st=structure(nv,E); d,loops,br,blocks,comps=st
            far={(v,i):reach(nv,E,E[i][0] if E[i][1]==v else E[i][1],{i})|{i} for i in br for v in E[i]}
            att={(bi,v):reach(nv,E,v,set(B[1])) for bi,B in enumerate(blocks) for v in B[0]}
            pre=(*st,far,att)
            for _ in range(reps):
                lo=[3 if u==v else 1 for u,v in E]; seen=set()
                for i,e in enumerate(E):
                    if e[0]!=e[1]:
                        if e in seen: lo[i]=2
                        seen.add(e)
                w=rng.pareto(rng.choice([.4,1.,3.]),len(E)); w*= (rng.random(len(E))<rng.choice([.2,.5,1.]))
                l=np.array(lo)+np.floor(w*rng.choice([1,5,50])); m=l.sum()
                D=l@R@l/m+h@l-m*(c+5)/4
                Dl,info,m,c_=audit(nv,E,l,pre); n+=1
                worst=min(worst,(Dl-D)/m)
                if all(q[0] in 'ST' for q in info): eq=max(eq,abs(Dl-D))
                for q in info:
                    if q[0]=='O' and q[2]>=1:
                        if q[1]==1: sO1=min(sO1,q[3]-.25)
                        else: sO=min(sO,q[3]-.25-(q[1]-1)/12)
                    if q[2]==0: s0=min(s0,q[3]-q[1]/12)
                    if q[0] in 'QTD': tight=min(tight,q[3]-.25)
                # spacing lemma and combined inequality (E3')
                Qs=[q for q in info if q[0] in 'QD']; r=len(Qs)
                U=sum((q[4][0]-q[4][1])**2 for q in Qs)
                if m>=12*r and r: space=min(space,U-16/3*(r**3-r))
                g=sum(1 for q in info if q[0]=='S'); o=[q for q in info if q[0]=='O']; T_=sum(1 for q in info if q[0]=='T')
                if len(info)>1 and g>=2 and c>=4 and m>=12*r:
                    S_i=[q[3] for q in info if q[0]=='S']
                    # q := edges not in good loops or their bridges
                    keep=set()
                    for i in loops:
                        v=E[i][0]
                        if d[v]==3:
                            keep.add(i); keep|={j for j in br if v in E[j]}
                    qq=m-sum(l[i] for i in keep); ra=min(g,r); so=sum(q[3]-.25 for q in o)
                    B=m*(-.25+g/8-5*(g-2)**2/(24*g))-5*(g-2)/(6*g)*qq-5/(6*g)*qq*qq/m-(2*g-1)-1.5*(r+len(o)+T_-1)-.75*r+.5*ra-4/3*((r**3-r)-ra*r*(r-1))/m-m*so
                    e3=min(e3,B-D)
        print('c=%d done %d samples %.0fs: min (D_loc-D)/m=%.2e, max|D_loc-D| on kernels with only S and trivial components (Q: see treelike_identity.py)=%.1e, min sigma(c_K=1)=%.5f, min sigma-(c_K-1)/12 (c_K>=2)=%.5f, min S-c/12 (k=0)=%.4f, min sigma(T,Q,D)=%.1e, spacing slack=%.2f, E3 slack=%.4f'%(c,n,time.time()-t,worst,eq,sO1,sO,s0,tight,space,e3),flush=True)
