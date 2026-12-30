"""Phi_max(H) = max_x 1 + x^T R x + sum half_i x_i  over simplex, for all kernels.  Numeric active set, exact re-solve on the support."""
import numpy as np, pickle, sys, time
from fractions import Fraction as Fr
from kern import *
from kenum import from_canon, kernels
def fast(nv,E):
    """float R, half, A"""
    m=len(E); d=np.array(degs(nv,E)); r=.5-1/d
    def lap(cut=None):
        N=nv+m+(cut is not None); L=np.zeros((N,N))
        for i,(u,v) in enumerate(E):
            for a,b in ((u,nv+i),(v,nv+i if cut!=i else nv+m)):
                g=1/r[a]; L[a,a]+=g;L[b,b]+=g;L[a,b]-=g;L[b,a]-=g
        return L
    def res(L):
        G=np.linalg.inv(L+1.0/len(L)); q=np.diag(G); return q[:,None]+q[None,:]-2*G
    R0=res(lap()); R=R0[nv:,nv:]; half=np.zeros(m)
    # rho_i from R: ends of edge i.  cut edge i: use series/parallel: R(z_u,z_v)=g -> rest resistance s: 1/g=1/(ru+rv)+1/s ; rho=ru+rv+s
    for i,(u,v) in enumerate(E):
        if u==v: half[i]=1/(4*r[u]); continue
        g=R0[u,v]; q=1/g-1/(r[u]+r[v])
        if q>1e-9: half[i]=1/(2*(r[u]+r[v]+1/q))
    A=-(m-nv+1)/2-m/2-half.sum()
    for v in range(nv):
        ends=[i for i,(a,b) in enumerate(E) for x in (a,b) if x==v]
        A+=(d[v]-1)**2/(d[v]-2)-d[v]/(2*(d[v]-2)**2)*R[np.ix_(ends,ends)].sum()
    return R,half,A
def qp(R,q,tol=1e-11):
    """max x^T R x + q.x on the simplex, R conditionally negative definite. returns value,x"""
    m=len(q)
    if m==1: return R[0,0]+q[0],np.ones(1)
    S=[int(np.argmax(q))]; x=np.zeros(m); x[S[0]]=1
    for it in range(500):
        g=2*R@x+q; lam=max(g[S]) if len(S)==1 else (g@x)
        j=int(np.argmax(g))
        if g[j]<=lam+tol: break
        if j not in S: S.append(j)
        while True:
            k=len(S); M=np.zeros((k+1,k+1)); M[:k,:k]=2*R[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1
            rhs=np.concatenate([-q[S],[1]]); sol=np.linalg.lstsq(M,rhs,rcond=None)[0][:k]
            if sol.min()>1e-13:
                x=np.zeros(m); x[S]=sol; break
            cur=x[S]; t=min(cur[i]/(cur[i]-sol[i]) for i in range(k) if sol[i]<=1e-13 and cur[i]-sol[i]>0)
            new=cur+t*(sol-cur); x=np.zeros(m); x[S]=np.maximum(new,0); S=[s for s in S if x[s]>1e-12]
            if len(S)==0: raise Exception
    return x@R@x+q@x,x
if __name__=='__main__':
    for c in range(2,int(sys.argv[1])+1):
        t=time.time()
        try: K=pickle.load(open('kern%d.pkl'%c,'rb'))
        except: K=sorted(kernels(c))
        res=[]
        for f in K:
            nv,E=from_canon(f); R,h,A=fast(nv,E); v,x=qp(R,h); res.append((1+v,nv,E,x,A))
        res.sort(key=lambda z:-z[0]); bound=5/2+(c-1)/4+(0 if c==2 else 1/18 if c==3 else 1/24)
        print('c=%d kernels %d  max Phi=%.10f  conjectured %.10f  time %.1fs'%(c,len(K),res[0][0],bound,time.time()-t))
        for v,nv,E,x,A in res[:7]:
            print('   Phi=%s ~%.8f excess=%.6f nv=%d A=%.4f'%(Fr(v).limit_denominator(5000),v,v-5/2-(c-1)/4,nv,A),[(e,str(Fr(y).limit_denominator(200))) for e,y in zip(E,x)])
        sys.stdout.flush()
