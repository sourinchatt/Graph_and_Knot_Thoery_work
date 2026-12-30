"""Test of the formula for subgraphs with one loop in the proof of Proposition 9.1, by exact enumeration on the 2x2x3 box (12 vertices, 20 edges),
for the linking numbers with three dual curves.  Also compared: Forman's determinant formula.  Usage: python3 unicycles.py"""
import numpy as np, itertools, sys
from curves import *
N=(2,2,3)
E=edges(N); V=list(np.ndindex(*N)); ix={v:i for i,v in enumerate(V)}; n=len(V); m=len(E)
print("vertices",n,"edges",m)
curves={"plaquette round edge":square(0,0,0,1,1,1) , "2x1 rectangle":square(-1,-1,0,1,2,2), "bent curve":None}
# bent curve : boundary of the union of two perpendicular dual plaquettes, as a list of dual vertices
curves["bent curve"]=[(-1,0,0),(0,0,0),(0,0,1),(0,1,1),(-1,1,1),(-1,1,0)]
def lap(a,theta):
    D=np.zeros((n,n),complex)
    for q,(d,x,y) in enumerate(E):
        i,j=ix[x],ix[y]; w=np.exp(1j*theta*a[d][x]); D[i,i]+=1; D[j,j]+=1; D[i,j]-=w; D[j,i]-=np.conj(w)
    return D
def energy(av):
    B=np.zeros((m,n))
    for q,(d,x,y) in enumerate(E): B[q,ix[x]]=-1; B[q,ix[y]]=1
    phi=np.linalg.lstsq(B,av,rcond=None)[0]; r=av-B@phi
    return r@r
kappa=round(np.linalg.det(lap(np.zeros((3,)+N),0).real[1:,1:])); print("spanning trees",kappa)
A={k:one_form(c,N) for k,c in curves.items()}
for k in A: print(k,"curl check",check_curl(A[k],curves[k],N))
av={k:np.array([A[k][d][x] for d,x,y in E]) for k in A}
theta=0.9
forman={k:0.0 for k in A}; uni={k:0 for k in A}; nuni=0; ustsum={k:0.0 for k in A}
# enumerate n-edge subsets; keep those whose components all have exactly one cycle
EI=[(ix[x],ix[y]) for d,x,y in E]
for S in itertools.combinations(range(m),n):
    par=list(range(n)); pot={k:[0]*n for k in A}
    cyc=[]; ok=True; ncyc=[0]*n
    # union find without potentials first
    def find(u):
        while par[u]!=u: u=par[u]
        return u
    extra=[]; adj=[[] for _ in range(n)]
    for q in S:
        u,v=EI[q]; ru,rv=find(u),find(v)
        if ru==rv:
            if ncyc[ru]: ok=False;break
            ncyc[ru]=1; extra.append(q)
        else:
            if ncyc[ru] and ncyc[rv]: ok=False;break
            par[ru]=rv; ncyc[rv]|=ncyc[ru]; adj[u].append((v,q,1)); adj[v].append((u,q,-1))
    if not ok: continue
    # holonomies
    lk={k:[] for k in A}; glen=[]
    for q in extra:
        u,v=EI[q]; st=[(v,-1,{k:0 for k in A},0)]; 
        while st:
            w,pq,h,l=st.pop()
            if w==u: break
            for (t,qq,s) in adj[w]:
                if qq!=pq: st.append((t,qq,{k:h[k]+s*int(av[k][qq]) for k in A},l+1))
        for k in A: lk[k].append(h[k]+int(av[k][q]))
        glen.append(l+1)
    for k in A: forman[k]+=np.prod([2-2*np.cos(theta*x) for x in lk[k]])
    if len(extra)==1:
        nuni+=1
        for k in A: uni[k]+=lk[k][0]**2
print("connected spanning unicycles",nuni)
for k in A:
    print("%-22s det(Delta_theta)=%.8f  CRSF sum=%.8f | sum_U lk^2=%d  kappa*E(c)=%.6f  E(c)=%.6f"%(k,np.linalg.det(lap(A[k],theta)).real,forman[k],uni[k],kappa*energy(av[k]),energy(av[k])))
