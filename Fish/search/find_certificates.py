"""Floating-point search for parametric certificates with case constraints (nothing here has to be trusted: the two verifiers check the output).
A certificate for family f on [t_0, t_n], with case constraints sgn_c*(q - q0_c) >= 0, is tight along the block graph of f."""
import sys, time, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as ss, scipy.linalg as sl, clarabel, sympy as sp
from itertools import product, combinations, permutations
from flagdata import Data, lcode, fcode, densities
from locdata import Loc
from fam import FAM, W, VAR, xy
F=Data(5); Lc=Loc(5); N=F.N; D=F.D; NM=F.NM
T3=[]
for B in F.blocks:
    m=len(B['fl']); T=np.zeros((N,m,m)); i,j,h,c=B['ent'].T; np.add.at(T,(h,i,j),c/D); T3.append((T+T.transpose(0,2,1))/2)
TL=[]   # localizing: (KL, ML) as (N,m,m)
for B in Lc.blocks:
    m=len(B['fl']); A=np.zeros((N,m,m)); C=np.zeros((N,m,m)); i,j,h,cn,ca=B['ent'].T; np.add.at(A,(h,i,j),cn/D); np.add.at(C,(h,i,j),ca/D); TL.append(((A+A.transpose(0,2,1))/2,(C+C.transpose(0,2,1))/2))
SYM={}
def symkernels(f,blocks):
    """kernel vectors as functions of the mass variables, built as in the verifiers (dedup by polynomial vector; family B: difference/s)"""
    key=(f,id(blocks))
    if key in SYM: return SYM[key]
    K,e=FAM[f]; var=VAR[f]; nv=max(var)+1; X=sp.symbols('x0:%d'%nv); k=len(e); out=[]
    for B in blocks:
        t=B['t']; fsz=B['f']; ks=[]
        for phi in product(range(k),repeat=t):
            if t and lcode(phi,K,e)!=B['ty']: continue
            v=[sp.Integer(0)]*len(B['fl'])
            for psi in product(range(k),repeat=fsz-t):
                c=fcode(phi,psi,K,e); v[B['ix'][c]]+=sp.prod([X[var[a]] for a in psi])
            v=[sp.expand(a) for a in v]
            if v not in ks: ks.append(v)
        if f=='B':
            rep=[False]*len(ks); s=X[2]
            for i in range(len(ks)):
                for j in range(i):
                    if rep[j]: continue
                    d=[sp.expand(a-b) for a,b in zip(ks[i],ks[j])]
                    if all(sp.Poly(a,*X).is_zero or all(m[2]>=1 for m in sp.Poly(a,*X).monoms()) for a in d):
                        ks[i]=[sp.expand(a/s) for a in d]; rep[i]=True; break
        out.append((sp.lambdify(X,ks,'numpy') if ks else None,len(ks)))
    SYM[key]=out; return out
def masses(f,t):
    w=W[f](t); var=VAR[f]; nv=max(var)+1; x=[None]*nv
    for a,v in zip(w,var): x[v]=a
    return w,x
def kern(f,t,blocks):
    w,x=masses(f,t); return [np.array(P(*x),float).reshape(n,-1) if n else np.zeros((0,len(B['fl']))) for (P,n),B in zip(symkernels(f,blocks),blocks)]
def pivots(k):
    if len(k)==0: return []
    r=np.linalg.matrix_rank(k,tol=1e-10); assert r==len(k),('kernel vectors dependent',r,len(k)); q,_,pv=sl.qr(k,pivoting=True,mode='economic'); return sorted(int(a) for a in pv[:len(k)])
def bmat(k,P,m):
    rest=[i for i in range(m) if i not in P]; Bm=np.zeros((m,len(rest))); Bm[rest,range(len(rest))]=1
    if P: Bm[P,:]=-np.linalg.solve(k[:,P],k[:,rest])
    return Bm
def cols(T,Bm,sc):
    """column -sc*<B E_ab B^T, T_H> for packed upper triangle (a<=b, column-major), off-diagonal doubled"""
    n=Bm.shape[1]
    if n==0: return np.zeros((N,0))
    TT=np.einsum('hij,ia,jb->hab',T,Bm,Bm,optimize=True); return np.stack([-sc*TT[:,a,b]*(1 if a==b else 2) for b in range(n) for a in range(b+1)],1)
class Problem:
    def __init__(s,f,cases,useloc,tmid,eta=0.):
        s.f=f; s.cases=cases; s.useloc=useloc; s.eta=eta; s.exact=eta==0
        K,e=FAM[f]; w,_=masses(f,tmid); p=densities(F,K,e,w); s.T=p>0 if s.exact else np.zeros(N,bool)
        p4=Lc.LA@p/D; s.supp4=p4>1e-14
        s.piv=[pivots(k) for k in kern(f,tmid,F.blocks)] if s.exact else [[] for _ in F.blocks]
        s.lpiv=[pivots(k) for k in kern(f,tmid,Lc.blocks)] if (s.exact and useloc) else [[] for _ in Lc.blocks]
    def system(s,t):
        f=s.f; w,_=masses(f,t); x,y=xy(f,w); U=48*y+s.eta
        kq=kern(f,t,F.blocks) if s.exact else [np.zeros((0,len(B['fl']))) for B in F.blocks]
        Bs=[bmat(k,P,len(B['fl'])) for k,P,B in zip(kq,s.piv,F.blocks)]
        Mc=[(F.B-8*x*F.A).T/D]; dims=[]
        for T,Bm in zip(T3,Bs): Mc.append(cols(T,Bm,1.)); dims.append(('R',Bm.shape[1]))
        if s.useloc:
            kl=kern(f,t,Lc.blocks) if s.exact else [np.zeros((0,len(B['fl']))) for B in Lc.blocks]
            BL=[bmat(k,P,len(B['fl'])) for k,P,B in zip(kl,s.lpiv,Lc.blocks)]
        for sg,q0 in s.cases:
            J=-(sg*(Lc.KQ-q0*Lc.LA)/D).T
            if s.exact: J[:,s.supp4]=0      # these multipliers are zero in a tight certificate
            Mc.append(J); dims.append(('nu',len(Lc.lin)))
            if s.useloc:
                for (KLm,MLm),Bm in zip(TL,BL): Mc.append(cols(sg*(KLm-q0*MLm),Bm,1.)); dims.append(('S',Bm.shape[1]))
        return dict(M=np.hstack(Mc),rhs=U-F.obj/D,dims=dims,x=x,y=y)
    def layout(s,S):
        """index ranges of the PSD blocks and of the nonnegative multipliers in z (after the NM multipliers mu)"""
        o=NM; psd=[]; nn=[]; fixed0=[]
        for kind,n in S['dims']:
            if kind=='nu':
                for l in range(n):
                    (fixed0 if (s.exact and s.supp4[l]) else nn).append(o+l)
                o+=n
            else:
                psd.append((o,n)); o+=n*(n+1)//2
        return psd,nn,fixed0,o
def rowsplit(M,T):
    if len(T)==0: return T,T
    U,sv,_=np.linalg.svd(M[T]); r=int((sv>1e-8*sv[0]).sum()); L=U[:,r:].T
    if L.shape[0]==0: return T,T[:0]
    q,_,pv=sl.qr(L,pivoting=True); dr=np.array(sorted(T[pv[:L.shape[0]]])); return np.array([h for h in T if h not in dr]),dr
def solve(P,S,target=None,reg=1e-2):
    M=S['M']; n0=M.shape[1]; n=n0+1; psd,nn,fixed0,o=P.layout(S); assert o==n0
    sc=np.ones(n0)
    for a0,m in psd:
        k=a0
        for b in range(m):
            for a in range(b+1): sc[k]=1 if a==b else 1/np.sqrt(2); k+=1
    Ms=np.hstack([M*sc,np.zeros((N,1))]); T=np.nonzero(P.T)[0]; kr,dr=rowsplit(M,T)
    A=[ss.csc_matrix(Ms[kr])]; b=[-S['rhs'][kr]]; C=[clarabel.ZeroConeT(len(kr))]
    if fixed0:
        Z=ss.coo_matrix((np.ones(len(fixed0)),(range(len(fixed0)),fixed0)),shape=(len(fixed0),n)); A.append(ss.csc_matrix(Z)); b.append(np.zeros(len(fixed0))); C.append(clarabel.ZeroConeT(len(fixed0)))
    Mi=-Ms[~P.T]; Mi[:,n0]=1; A.append(ss.csc_matrix(Mi)); b.append(S['rhs'][~P.T]); C.append(clarabel.NonnegativeConeT(int((~P.T).sum())))
    if nn:
        G=ss.coo_matrix((-np.ones(len(nn)),(range(len(nn)),nn)),shape=(len(nn),n)); A.append(ss.csc_matrix(G)); b.append(np.zeros(len(nn))); C.append(clarabel.NonnegativeConeT(len(nn)))
    for a0,m in psd:
        if m==0: continue
        L=m*(m+1)//2; G=ss.coo_matrix((-np.ones(L),(range(L),range(a0,a0+L))),shape=(L,n)); dg=[c*(c+1)//2+c for c in range(m)]
        A.append(ss.csc_matrix(G+ss.coo_matrix((np.ones(m),(dg,[n0]*m)),shape=(L,n)))); b.append(np.zeros(L)); C.append(clarabel.PSDTriangleConeT(m))
    q=np.zeros(n); Pq=ss.csc_matrix((n,n))
    if target is None: q[n0]=-1
    else:
        A.append(ss.csc_matrix(([-1.],([0],[n0])),shape=(1,n))); b.append(np.array([-target])); C.append(clarabel.NonnegativeConeT(1)); Pq=ss.identity(n,format='csc')*reg
    st=clarabel.DefaultSettings(); st.verbose=False; st.max_threads=2; st.max_iter=400
    sol=clarabel.DefaultSolver(Pq,q,ss.vstack(A,format='csc'),np.concatenate(b),C,st).solve(); z=np.array(sol.x)
    return z[:n0]*sc,z[n0],str(sol.status),kr,dr
def margins(P,S,z):
    s=S['M']@z+S['rhs']; psd,nn,fixed0,o=P.layout(S); ev=[]
    for a0,m in psd:
        if m==0: continue
        R=np.zeros((m,m)); k=a0
        for b in range(m):
            for a in range(b+1): R[a,b]=R[b,a]=z[k]; k+=1
        ev.append(np.linalg.eigvalsh(R)[0])
    return (abs(s[P.T]).max() if P.T.any() else 0.),(s[~P.T].min() if (~P.T).any() else 9.),min(ev) if ev else 9.,(min(z[nn]) if nn else 9.)
def make(f,cases,useloc,nodes,fn,eta=0.,frac=.6,quiet=False):
    nodes=[round(t*2**50)/2**50 for t in nodes]; P=Problem(f,cases,useloc,.5*(nodes[0]+nodes[-1]),eta); nd=[]; t0=time.time(); worst=9
    for t in nodes:
        S=P.system(t); z,d,st,kr,dr=solve(P,S); z2=z
        if d>0:
            z2,_,st2,_,_=solve(P,S,frac*d); m=margins(P,S,z2)
            if not (m[1]>.3*frac*d and m[2]>.3*frac*d and m[0]<1e-7): z2=z
        m=margins(P,S,z2); worst=min(worst,d); nd.append((t,z2))
        if not quiet: print(f'{f} t={t:.10f} x={S["x"]:.10f} max margin {d:.3e} {st}; chosen: tight residual {m[0]:.1e}, slack {m[1]:.2e}, eig {m[2]:.2e}, nu {m[3]:.1e}  {time.time()-t0:.0f}s',flush=True)
    psd,nn,fixed0,o=P.layout(P.system(nodes[0]))
    with open(fn,'w') as out:
        out.write(f"{f} {round(eta*2**40)} {len(nd)} {len(cases)} {int(useloc)}\n")
        for sg,q0 in cases: out.write(f"{sg} {round(q0*2**40)}\n")
        wl=lambda v:out.write(' '.join(map(str,[len(v)]+[int(a) for a in v]))+'\n')
        for p in P.piv: wl(p)
        if useloc:
            for p in P.lpiv: wl(p)
        for t,z in nd:
            zi=np.round(z*2**30).astype(np.int64)
            for k in nn: zi[k]=max(zi[k],0)
            for k in fixed0: zi[k]=0
            out.write(str(round(t*2**50))+' '+' '.join(map(str,zi))+'\n')
        for a,b in zip(nodes,nodes[1:]):
            if not P.exact: wl([]); wl([]); continue
            S=P.system((a+b)/2); T=np.nonzero(P.T)[0]; kr,dr=rowsplit(S['M'],T)
            # pivot variables: an independent set of columns of the tight equations among mu and the moment-block entries (never the case variables)
            nq=NM+sum(n*(n+1)//2 for kind,n in S['dims'] if kind=='R')
            q,r,pv=sl.qr(S['M'][kr][:,:nq],pivoting=True,mode='economic'); assert abs(r[len(kr)-1,len(kr)-1])>1e-9*abs(r[0,0]),'pivot system singular'
            wl(sorted(pv[:len(kr)])); wl(dr)
    return worst
from scipy.optimize import brentq
def tpar(f,x):
    """parameter of the curve f at which F2 = x"""
    rng={'S3':(.6,.95),'S2':(.6,.95),'H':(.38,.6),'B':(.31,.41)}[f]; return brentq(lambda t:xy(f,W[f](t))[0]-x,*rng,xtol=1e-15)
at=lambda f,*xs:[tpar(f,x) for x in xs]                                 # nodes given by their values of x
between=lambda f,x0,x1,n:list(np.linspace(tpar(f,x0),tpar(f,x1),n))
qA,qB,qC=17/20,13/20,11/50                                                # thresholds of the case constraints
JOBS={
 'sigma3':('S3',[],False,at('S3',-.01719,-.0168,-.0160,-.0145,-.012,-.009,-.006,-.003,-.001,.0005,.0018,.0027,.0033)),
 'sigma3_case':('S3',[(1,qA)],True,between('S3',.0031,.0049,5)),
 'sigma2_case':('S2',[(1,qB),(-1,qA)],False,between('S2',.0031,.0049,3)),
 'eta_case1':('H',[(-1,qB)],False,between('H',.0031,.0049,3)),
 'eta':('H',[],False,at('H',.0047,.0051,.0057,.0067,.008,.010,.0125,.015,.0175,.0195,.0212,.0226,.0236)),
 'eta_case2':('H',[(1,qC)],False,between('H',.0234,.0291,7)),
 'beta_case':('B',[(-1,qC)],False,between('B',.0234,.0291,5)),
 'beta':('B',[],False,at('B',.0289,.0297,.0310,.0330,.0355,.0385,.0418)+[.4])}
if __name__=='__main__':
    out=sys.argv[1] if len(sys.argv)>1 else 'new_certificates'; os.makedirs(out,exist_ok=True)
    for name in (sys.argv[2:] or JOBS):
        f,cs,ul,nodes=JOBS[name]; worst=make(f,cs,ul,nodes,os.path.join(out,name+'.txt')); print('==',name,'smallest maximal margin %.3e'%worst,flush=True)
