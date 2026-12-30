"""Improved master inequality (M') against the exact best family, exact Fractions.
Changes w.r.t. proof.md (M):  sum sigma >= 13*o1/180 + (c_o-o)/12  (o1 = number of type-O components with c_K=1);
q >= 4r + c_o + 3o + t - 1 ;  feasibility g-2 >= 2*o1 - o + t ;  spacing term used only when m >= 12r ;
bridgeless kernels: D <= -m(c/12+1/4)."""
from fractions import Fraction as F
from thresh2 import I24,II24,III24
def Dwin(m,c):
    v=[x for x in (I24(m,c),II24(m,c),III24(m,c)) if x is not None]
    return F(max(v),24*m)
def upper(m,c,g,o,o1,co,t):
    r=c-g-co
    if r<0 or o1>o or co<o1+2*(o-o1) or (o>0 and co<o) or g-2<2*o1-o+t: return None
    if o==0 and g-2<t: return None
    sig=F(13*o1,180)+F(co-o,12)
    ra=min(g,r) if g>=2 else min(1,r) if g==1 else 0
    sp=F(4,3*m)*((r**3-r)-ra*r*(r-1)) if m>=12*r else 0
    base=-F(3,2)*(r+o+t-1)-F(3,4)*r+F(ra,2)-sp-m*sig
    if g>=2:
        q=4*r+co+3*o+t-1; E=F(7,12)-F(g,12)-F(5,6*g)
        return base+m*E-F(5*(g-2),6*g)*q-F(5,6*g)*F(q*q,m)-(2*g-1)
    if g==1: return base-F(m,8)-1
    return base-F(m,4)
def types(c):
    for g in range(0,c+1):
        for o in range(0,c-g+1):
            for o1 in range(0,o+1):
                for co in range(max(o,o1+2*(o-o1)),c-g+1):
                    if o==0 and co: continue
                    if o==0 and g<5: continue          # TL with g<=4: exact moves / exact TL search
                    t=0 if o>0 else 1
                    if g-2<2*o1-o+t: continue
                    yield g,o,o1,co,t
def fails(m,c,T):
    w=Dwin(m,c); out=[ty for ty in T if (lambda u: u is not None and u>=w)(upper(m,c,*ty))]
    if -m*(F(c,12)+F(1,4))>=w: out.append('bridgeless')
    return out
if __name__=='__main__':
    for c in list(range(7,21))+[25,30,40,60,100]:
        T=list(types(c)); last=None
        for m in range(30*c,4*c-2,-1):
            f=fails(m,c,T)
            if f: last=(m,f); break
        print('c=%d: excluded for %d <= m <= 30c (m_0=%.2fc, n>=%d); first failure at m=%d:'%(c,last[0]+1,(last[0]+1)/c,last[0]+2-c,last[0]),last[1][:4],flush=True)
