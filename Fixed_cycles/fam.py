"""Closed-form values D = K_E+1/2 - m(5/2+(c-1)/4) for chain families: ends S (one loop) or Y (cherry), J triangles hung on the middle path.
III = S-S (J=c-2), II = S-Y (J=c-3), I = Y-Y (J=c-4).  All bridges length 1, pendant cycles in the middle have length 3."""
from fractions import Fraction as Fr
import sys
def DS(X,m): return -Fr((m-2*X)**2,8*m)                       # -(m/2)(1/2-X/m)^2
def DY(X,m):
    t=X-2; a=t//2; b=t-a
    if a<3: return None
    s=Fr(m,8)-Fr((m-2*X)**2,12*m)-3
    for l in (a,b): s-=Fr((m-2*l)**2,8*m)+Fr((m-2*l-2)**2,12*m)
    return s
def chain(J,d,m): return -Fr(3,2)*(J+1)-Fr(3,4)*J-Fr(9*J,2*m)-Fr(J*d*d,4*m)-Fr(4*J*(J*J-1),3*m)
def fam(kind,c,m):
    J=c-{'III':2,'II':3,'I':4}[kind]
    if J<0: return None
    A,B={'III':(DS,DS),'II':(DS,DY),'I':(DY,DY)}[kind]; tot=m-4*J-1; best=None
    # concave in X: scan a window round the float optimum by ternary search
    lo,hi=3,tot-3
    f=lambda X:(lambda u,v: None if u is None or v is None else u+v+chain(J,tot-2*X,m))(A(X,m),B(tot-X,m))
    if kind=='I': rng=range(max(lo,tot//2-3),min(hi,tot//2+4)+1)
    elif kind=='III': rng=range(max(lo,tot//2-2),min(hi,tot//2+3)+1)
    else: rng=range(max(lo,int(tot*.38)-3),min(hi,int(tot*.52)+4)+1)
    for X in rng:
        v=f(X)
        if v is not None and (best is None or v>best[0]): best=(v,X)
    return best
if __name__=='__main__':
    for c in list(range(4,13))+[15,20,30,40,60,100]:
        last=None; out=[]
        m=max(4*c+4,20); M=max(700,45*c)
        while m<=M:
            v={k:fam(k,c,m) for k in('I','II','III')}; v={k:x[0] for k,x in v.items() if x}
            b=max(v.values()); key='='.join(k for k in v if v[k]==b)
            if key!=last: out.append('%s from m=%d (n=%d)'%(key,m,m-c+1)); last=key
            m+=1
        print('c=%d:'%c,'; '.join(out),flush=True)
