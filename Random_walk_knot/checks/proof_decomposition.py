"""Exact test of the decomposition Sigma_1 - Sigma_2 + Sigma_3 in the proof of the estimate for distant pairs (Proposition 10.6), over all polygons of a 4 x 3 x 2 box
with killed walks.  Usage: python3 proof_decomposition.py   (about a minute)."""
import numpy as np, itertools, sys, time
from collections import defaultdict
sys.setrecursionlimit(10000)
t0=time.time()
dims=(4,3,2)
V=list(itertools.product(*[range(d) for d in dims])); id_={v:i for i,v in enumerate(V)}
nb=[[] for _ in V]
for v in V:
    for j in range(3):
        for sg in (1,-1):
            w=list(v);w[j]+=sg;w=tuple(w)
            if w in id_: nb[id_[v]].append(id_[w])
n=len(V)
P=np.zeros((n,n))
for i in range(n):
    for j in nb[i]: P[i,j]=1/6
G=np.linalg.inv(np.eye(n)-P)
X=np.array(V,float)
# centre 0 := vertex (0,1,0); "y" := far end
o=np.array([0,1,0.]); yy=np.array([3,1,1.])
dist=np.linalg.norm(X-o,axis=1)
rB=1.0+1e-9; rP=1.8     # B = {|v|<=1}, B+ = {|v|<=1.8}
inB=dist<=rB; inP=dist<=rP
print("vertices",n,"B:",inB.sum(),"B+:",inP.sum())
def psi(p,c,s): return max(1-np.linalg.norm(p-c)/s,0)
s0=1.0; sy=1.2
W0=np.zeros((n,n,3));Wy=np.zeros((n,n,3))
for i in range(n):
    for j in nb[i]:
        mid=(X[i]+X[j])/2; e=X[j]-X[i]
        W0[i,j]=psi(mid,o,s0)*e; Wy[i,j]=psi(mid,yy,sy)*e
# V_0 must depend only on edges with both ends in B, V_y only on edges with an end outside B+
for i in range(n):
    for j in nb[i]:
        if np.any(W0[i,j]!=0): assert inB[i] and inB[j]
        if np.any(Wy[i,j]!=0): assert not(inP[i] and inP[j])
def Vof(path,Wt): return sum((Wt[path[k],path[k+1]] for k in range(len(path)-1)),np.zeros(3))
diamM=np.linalg.norm(X[:,None]-X[None],axis=2)
def diam(vs): vs=list(vs); return diamM[np.ix_(vs,vs)].max()
Rs=2.0
def chi(vs):
    t=diam(vs)/Rs
    return max(0,min(1,(t-0.6)/0.5, (1.9-t)/0.5))      # some Lipschitz cutoff that really varies
# enumerate polygons
polys=[]
def dfs(st,path,used):
    u=path[-1]
    for v in nb[u]:
        if v==st and len(path)>=4 and path[1]<path[-1]: polys.append(tuple(path))
        elif v>st and not used[v]:
            used[v]=True;path.append(v);dfs(st,path,used);path.pop();used[v]=False
for st in range(n):
    u=[False]*n;u[st]=True;dfs(st,[st],u)
print("polygons",len(polys),round(time.time()-t0,1),flush=True)
def w(vs): vs=list(vs); return 6.0**(-len(vs))*np.linalg.det(G[np.ix_(vs,vs)])
tot=0;S1=0;S2=0;S3=0;sumR=0
pairs=0;bij=0;notR=0
inner=defaultdict(float); Oset={}
seen=set(); ovc=0
for g in polys:
    L=len(g); wg=w(g); cyc=np.array(g)
    b=inB[cyc]; p=inP[cyc]
    idxB=np.nonzero(b)[0]
    cg=chi(g)
    full=list(g)+[g[0]]
    V0=Vof(full,W0);Vy=Vof(full,Wy)
    # membership in R: two vertices of B with both arcs leaving B+
    outs=np.nonzero(~p)[0]
    isR=False
    if len(outs):
        cs=np.concatenate([[0],np.cumsum(~p)])
        for a_,b_ in itertools.combinations(idxB,2):
            k=cs[b_+1]-cs[a_]
            if k>0 and cs[-1]-k>0: isR=True;break
    if isR: sumR+=wg*cg*(V0@Vy)
    else: tot+=wg*cg*(V0@Vy)
    good=(not isR) and len(outs)>0 and len(idxB)>=2
    notR+=good
    # all pairs (O,gamma_m): consecutive (cyclically) B-vertices a,b with the arc between them outside B = O, leaving B+
    m=len(idxB); found=0
    if m>=2:
        for t in range(m):
            i=idxB[t]; j=idxB[(t+1)%m]          # O runs from g[i] forward to g[j]
            le=(j-i)%L
            O=[g[(i+k)%L] for k in range(le+1)]
            M=[g[(j+k)%L] for k in range(L-le+1)]   # from O's end back to its start
            if all(inP[v] for v in O): continue
            pairs+=1
            inPl=all(inP[v] for v in M)
            found+=inPl
            VO=Vof(O,Wy);VM=Vof(M,W0)
            cO=chi(O)
            S1+=wg*cO*(VO@VM)
            if not inPl: S2+=wg*cO*(VO@VM)
            else: S3+=wg*(cg-cO)*(VO@VM)
            key=tuple(O) if O[0]<O[-1] else tuple(O[::-1]); sg=1 if O[0]<O[-1] else -1
            inner[key]+=wg*VM*sg
    assert found==(1 if good else 0),(found,good)
    bij+=found
print("polygons outside R leaving B+ with >=2 vertices in B:",notR," pairs with gamma_m in B+:",bij," all pairs:",pairs)
print("sum over gamma not in R  :",repr(tot))
print("Sigma1-Sigma2+Sigma3     :",repr(S1-S2+S3), " parts",S1,S2,S3)
# inner sums = w(O) * sum over walks of V_0(omega), from the net-flow formula
mx=0
for key,val in inner.items():
    O=list(key);a=O[-1];b=O[0]                         # gamma_m runs from the end of O to its start
    D=[v for v in range(n) if v not in set(O)]
    pos={v:i for i,v in enumerate(D)}
    if D:
        GD=np.linalg.inv(np.eye(len(D))-P[np.ix_(D,D)])
        g_=GD.T@P[a,D]; h_=GD@P[D,b]
    tot_=np.zeros(3)
    for i in range(n):
        for j in nb[i]:
            if np.any(W0[i,j]!=0):
                gi=1.0 if i==a else (g_[pos[i]] if i in pos else 0)
                hj=1.0 if j==b else (h_[pos[j]] if j in pos else 0)
                tot_+=gi*P[i,j]*hj*W0[i,j]
    wO=6.0**(-(len(O)-1))*np.linalg.det(G[np.ix_(O,O)])
    mx=max(mx,np.abs(val-wO*tot_).max()/max(1e-300,wO))
print("number of outer parts O:",len(inner)," largest |inner sum - w(O) E V_0(omega)|/w(O):",mx)
print("time",round(time.time()-t0,1))
