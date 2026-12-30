"""usage: python3 cert.py c m0 m1  -> exact maximum of K_E for n=m-c+1, all maximisers, certified exclusion of all other kernels"""
import pickle, sys, time, json, numpy as np, networkx as nx
from fractions import Fraction as Fr
from kenum import from_canon
from certlib import *
from asym import qp
from families import names
import kern
c,m0,m1=map(int,sys.argv[1:4]); t0=time.time()
forms=pickle.load(open('kern%d.pkl'%c,'rb')); K=[]
for i,f in enumerate(forms):
    H=Ker(*from_canon(f),idx=i)
    H.lines=[H.line([int(x) for x in H.lo])]
    v,x=qp(H.Rf,H.hf); H.lines.append(H.line(toint(x)))
    K.append(H)
A=np.array([[float(a) for a,b in H.lines] for H in K]); B=np.array([[float(b) for a,b in H.lines] for H in K])
slo=np.array([H.slo for H in K]); nm=names(c)
print('c=%d: %d kernels, exact data and 2 tangent lines each in %.0fs'%(c,len(K),time.time()-t0),flush=True)
def label(H,l):
    return nm.get(forms[H.idx],'other')
out=[]; tot={'lines':0,'tangent':0,'bnb':0,'nodes':0,'loose':0}
for m in range(m0,m1+1):
    ok=slo<=m; fb=np.where(ok,(A+B*m).min(1),-np.inf); order=np.argsort(-fb)
    best=None; ties=[]; st={'nodes':0,'loose':0}; ntan=nbb=0; done=np.zeros(len(K),bool)
    for i in order:
        if not ok[i]: break
        if best is not None and fb[i]<float(best)-1e-6: break
        H=K[i]; done[i]=True
        l=qp_box(H.Rf,H.hf,m,H.lo,np.full(H.k,m))
        if best is not None and H.boxbound(toint(l),H.lo,np.full(H.k,m),m)<best: ntan+=1; continue
        nbb+=1; best,ties=bnb(H,m,best,ties,st)
    # every kernel not treated above: float value only orders the kernels; the exclusion itself is exact
    rest=ok&~done; marg=float(best)-fb[rest]
    # decided exactly: some stored line a+b*m lies strictly below the exact record (Fractions)
    for i in np.where(rest)[0]:
        assert any(a+b*m<best for a,b in K[i].lines), (m,i)
    nlines=int(rest.sum())
    # dedupe maximisers up to isomorphism
    gs=[]
    for idx,l in ties:
        G=kern.build(K[idx].nv,K[idx].E,list(l))
        if not any(nx.is_isomorphic(G,g) for _,g,_ in gs): gs.append((idx,G,l))
    lab=sorted({label(K[idx],l) for idx,_,l in gs})
    out.append(dict(m=m,n=m-c+1,KE=str(best),KEf=float(best),D=float(best+Fr(1,2)-Fr((c+9)*m,4)),
        winners=[(label(K[idx],l),K[idx].E,list(map(int,l))) for idx,_,l in gs],excl_lines=nlines,excl_tangent=ntan,bnb=nbb,nodes=st['nodes'],
        minmargin=float(marg.min()) if nlines else None))
    for k in ('nodes','loose'): tot[k]+=st[k]
    tot['lines']+=nlines; tot['tangent']+=ntan; tot['bnb']+=nbb
    if m%25==0 or m==m1: print(' m=%d done, %.0fs'%(m,time.time()-t0),flush=True)
json.dump(out,open('results/cert%d.json'%c,'w'))
print('c=%d m=%d..%d: kernels excluded by stored lines %d, by tangent at m %d, branch-and-bound runs %d (nodes %d, loose %d); time %.0fs'%(c,m0,m1,tot['lines'],tot['tangent'],tot['bnb'],tot['nodes'],tot['loose'],time.time()-t0))
last=None
for o in out:
    key=' / '.join('%s'%w[0] for w in o['winners'])
    if key!=last: print('  n=%d (m=%d): %s   K_E=%s'%(o['n'],o['m'],key,o['KE'])); last=key
