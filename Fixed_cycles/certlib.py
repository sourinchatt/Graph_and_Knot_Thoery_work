"""Exact certification tools.
F(l) = K_E+1/2 = m + l^T R l/m + h.l ,  m = sum l.  F-1/2... is concave on the orthant and F(l)+1/2 is 1-homogeneous, so for ANY l*>0
   F(l) <= -1/2 + gradF(l*).l      for every l >= 0                                 (tangent bound)
Here F denotes K_E itself: K_E(l) = m - 1/2 + l^T R l/m + h.l  (Theorem 1)."""
import numpy as np
from fractions import Fraction as Fr
from exact import exact_data, scaled
class Ker:
    def __init__(s,nv,E,idx=None):
        s.nv,s.E,s.idx=nv,E,idx
        R,h,lo=exact_data(nv,E); s.R,s.h=R,h; s.lo=np.array(lo); s.k=len(E)
        s.Rn,s.den,s.hn,s.hd=scaled(R,h)
        s.Rf=np.array(R,float); s.hf=np.array(h,float); s.slo=int(s.lo.sum())
    def KE(s,l):
        """exact K_E at integer lengths l"""
        l=[int(x) for x in l]; m=sum(l)
        q=sum(l[i]*sum(s.Rn[i][j]*l[j] for j in range(s.k)) for i in range(s.k))
        return m-Fr(1,2)+Fr(q,s.den*m)+Fr(sum(a*b for a,b in zip(s.hn,l)),s.hd)
    def grad(s,ls):
        """exact gradient of K_E at a positive integer vector ls, as (list of integer numerators, common denominator)"""
        t=sum(ls); w=[sum(Rij*x for Rij,x in zip(row,ls)) for row in s.Rn]; q=sum(a*b for a,b in zip(ls,w))
        Dg=s.hd*s.den*t*t
        return [Dg+hn*s.den*t*t+(2*t*wi-q)*s.hd for hn,wi in zip(s.hn,w)],Dg
    def line(s,ls):
        """K_E <= alpha + beta*m for every feasible l with sum m (exact Fractions)"""
        num,Dg=s.grad(ls); mx=max(num)
        return Fr(-1,2)+Fr(sum(int(a)*b for a,b in zip(s.lo,num))-s.slo*mx,Dg),Fr(mx,Dg)
    def boxbound(s,ls,lo,hi,m):
        """exact upper bound for K_E over {lo<=l<=hi, sum=m}"""
        num,Dg=s.grad(ls); tot=sum(int(a)*b for a,b in zip(lo,num)); M=m-int(sum(lo))
        for i in sorted(range(s.k),key=lambda i:-num[i]):
            if M<=0: break
            t=min(M,int(hi[i]-lo[i])); tot+=t*num[i]; M-=t
        return Fr(-1,2)+Fr(tot,Dg)
def toint(l,scale=1<<24):
    v=[max(0,int(round(x*scale))) for x in l]
    if sum(v)==0: v=[1]*len(l)
    return v
def qp_box(R,h,m,lo,hi):
    """float: max l^T R l/m + h.l  on {lo<=l<=hi, sum l=m}; active set (port of opt.cpp). returns l or None"""
    k=len(lo); lo=lo.astype(float); hi=hi.astype(float)
    if (lo>hi+1e-12).any() or lo.sum()>m+1e-9 or hi.sum()<m-1e-9: return None
    l=lo.copy(); st=np.full(k,-1); rem=m-lo.sum()
    for i in range(k):
        if rem<=1e-12: break
        t=min(rem,hi[i]-lo[i]); l[i]+=t; rem-=t
        st[i]=1 if l[i]>=hi[i]-1e-12 else (0 if t>0 else -1)
        if hi[i]==lo[i]: st[i]=-1
    grad=lambda: 2*R@l/m+h
    for it in range(3000):
        Fr_=np.where(st==0)[0]; atopt=True
        if len(Fr_)>=2:
            g=grad(); f=len(Fr_); M=np.zeros((f+1,f+1)); M[:f,:f]=2*R[np.ix_(Fr_,Fr_)]/m; M[:f,f]=-1; M[f,:f]=1
            b=np.zeros(f+1); b[:f]=-g[Fr_]; d=np.linalg.solve(M,b)[:f]
            t=1.0; bi=-1; bs=0
            for a,i in enumerate(Fr_):
                if d[a]>1e-13 and (hi[i]-l[i])/d[a]<t: t=(hi[i]-l[i])/d[a]; bi=i; bs=1
                if d[a]<-1e-13 and (lo[i]-l[i])/d[a]<t: t=(lo[i]-l[i])/d[a]; bi=i; bs=-1
            t=max(t,0.0); l[Fr_]+=t*d
            if bi>=0: st[bi]=bs; l[bi]=hi[bi] if bs>0 else lo[bi]; atopt=False
        if not atopt: continue
        g=grad(); fixed=(hi==lo)
        if len(Fr_):
            lam=g[Fr_].mean(); w=1e-10; rel=-1
            for i in range(k):
                if fixed[i]: continue
                if st[i]==-1 and g[i]-lam>w: w=g[i]-lam; rel=i
                if st[i]==1 and lam-g[i]>w: w=lam-g[i]; rel=i
            if rel<0: break
            st[rel]=0
        else:
            A=[i for i in range(k) if st[i]==-1 and not fixed[i]]; B=[i for i in range(k) if st[i]==1 and not fixed[i]]
            if not A or not B: break
            a=max(A,key=lambda i:g[i]); bb=min(B,key=lambda i:g[i])
            if g[a]-g[bb]<1e-10: break
            st[a]=0; st[bb]=0
    return l
def bnb(K,m,best,ties,stats):
    """exact branch and bound of K_E over integer l>=lo, sum=m. best: exact Fraction (current record, or None).
    returns updated (best, ties) where ties = list of (K.idx, l) attaining best."""
    stack=[(K.lo.copy(),np.full(K.k,m))]
    while stack:
        lo,hi=stack.pop(); stats['nodes']+=1
        if lo.sum()>m or hi.sum()<m or (lo>hi).any(): continue
        l=qp_box(K.Rf,K.hf,m,lo,hi)
        if l is None: continue
        li=np.round(l).astype(int); integral=np.abs(l-li).max()<1e-6 and (li>=lo).all() and (li<=hi).all() and li.sum()==m
        ls=[int(x) for x in li] if integral and li.min()>0 else toint(l)
        U=K.boxbound(ls,lo,hi,m)
        if best is not None and U<best: continue
        if integral:
            v=K.KE(li)
            if best is None or v>best: best=v; ties=[(K.idx,tuple(li))]
            elif v==best: ties.append((K.idx,tuple(li)))
            if U==v: continue                    # tangent bound tight: li is the unique box maximiser
            stats['loose']+=1                    # bound not tight (float optimum inexact): split off li
            i=int(np.argmax(hi-lo))
            if hi[i]==lo[i]: continue
            a=hi.copy(); a[i]=li[i]; b=lo.copy(); b[i]=li[i]+1
            if li[i]>lo[i]:
                a2=hi.copy(); a2[i]=li[i]-1; stack.append((lo,a2))
            b2=lo.copy(); b2[i]=li[i]; a3=hi.copy(); a3[i]=li[i]
            # coordinate i fixed at li[i]: recurse on the rest
            if b2.sum()<=m: stack.append((b2,a3)) if (b2!=li).any() or (a3!=li).any() else None
            stack.append((b,hi)); continue
        fr=np.abs(l-np.round(l)); i=int(np.argmax(fr)); f=int(np.floor(l[i]))
        a=hi.copy(); a[i]=f; b=lo.copy(); b[i]=f+1
        stack.append((lo,a)); stack.append((b,hi))
    return best,ties

def bnbx(K,m,best,ties,stats,lo0,hi0):
    """as bnb but over the root box lo0<=l<=hi0"""
    saved=K.lo
    stack=[(lo0.copy(),hi0.copy())]
    while stack:
        lo,hi=stack.pop(); stats['nodes']+=1
        if lo.sum()>m or hi.sum()<m or (lo>hi).any(): continue
        l=qp_box(K.Rf,K.hf,m,lo,hi)
        if l is None: continue
        li=np.round(l).astype(int); integral=np.abs(l-li).max()<1e-6 and (li>=lo).all() and (li<=hi).all() and li.sum()==m
        ls=[int(x) for x in li] if integral and li.min()>0 else toint(l)
        U=K.boxbound(ls,lo,hi,m)
        if best is not None and U<best: continue
        if integral:
            v=K.KE(li)
            if best is None or v>best: best=v; ties=[(K.idx,tuple(li))]
            elif v==best: ties.append((K.idx,tuple(li)))
            if U==v: continue
            stats['loose']+=1
            i=int(np.argmax(hi-lo))
            if hi[i]==lo[i]: continue
            if li[i]>lo[i]:
                a2=hi.copy(); a2[i]=li[i]-1; stack.append((lo,a2))
            b2=lo.copy(); b2[i]=li[i]; a3=hi.copy(); a3[i]=li[i]
            if (b2!=li).any() or (a3!=li).any(): stack.append((b2,a3))
            b=lo.copy(); b[i]=li[i]+1; stack.append((b,hi)); continue
        fr=np.abs(l-np.round(l)); i=int(np.argmax(fr)); f=int(np.floor(l[i]))
        a=hi.copy(); a[i]=f; b=lo.copy(); b[i]=f+1
        stack.append((lo,a)); stack.append((b,hi))
    return best,ties
