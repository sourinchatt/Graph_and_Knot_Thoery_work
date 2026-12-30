"""24*m*D for the three families, exact integers; D = K_E + 1/2 - (c+9)m/4.  No floating point anywhere."""
def I24_brute(m,c):
    """four cycles: optimum over ALL (a1..a4) with given sum, by exact search over the balanced neighbourhood (loss is convex)"""
    J=c-4; A=m-4*J-5          # sum of the four cycle lengths = m - 4J - 1 - 4 (bridges)
    if A<12: return None
    q=A//4; best=None
    for a1 in range(q-1,q+3):
        for a2 in range(q-1,q+3):
            for a3 in range(q-1,q+3):
                a4=A-a1-a2-a3
                if min(a1,a2,a3,a4)<3: continue
                v=valI(m,J,a1,a2,a3,a4)
                if best is None or v>best: best=v
    return best
def valI(m,J,a1,a2,a3,a4):
    """24m*D for family I from the exact local losses (S, trivial cubic, Q)"""
    # lollipop i: S-term -(m-2a)^2/(8m); trivial vertex legs: (1/3)(m-2y)^2/(4m); Q: (1/(8m))[(m-2y1)^2+(m-2y2)^2]+3/4+9/(4m); bridges 3/2
    tot=0
    for a in (a1,a2,a3,a4): tot-=3*(m-2*a)**2
    for (x,y) in ((a1,a2),(a3,a4)):
        Y=[x+1,y+1,m-x-y-2]
        tot+=3*m*m*1-sum(2*(m-2*t)**2 for t in Y)   # m(k-2)/8 for k=3 -> 3m^2 (times 24m) ; legs (1/3)/(4m) -> 2(m-2y)^2
    left=a1+a2+3                                       # edges on the left of the first Q (two lollipops+bridges, plus the bridge to Q)
    for i in range(J):
        y1=left+4*i; y2=m-3-y1
        tot-=3*((m-2*y1)**2+(m-2*y2)**2)+18*m+54
    nb=4+J+1
    tot-=36*m*nb
    return tot
def II24(m,c):
    K=c-3; T=m-4*K-3; best=None
    if T<9: return None
    def val(a,b1,b2):
        X=b1+b2+2; d=X-a
        return -3*(m-2*a)**2+3*m*m-2*(m-2*X)**2-sum(3*(m-2*b)**2+2*(m-2*b-2)**2 for b in(b1,b2))-72*m-36*(K+1)*m-18*K*m-108*K-6*K*d*d-32*(K**3-K)
    def f(X2):
        b1=X2//2; b2=X2-b1; a=T-X2
        return val(a,b1,b2) if min(a,b1,b2)>=3 else None
    J=c-4; g=(3*J+8)*m-12*J*J-51*J-54; X0=(2*g)//(3*(4*J+9))      # start near 2b* (any start is fine: the test below is exact)
    for par in (0,1):
        X=max(6,X0-(X0-par)%2)
        if f(X) is None:
            X=6+par
            while X<=T-3 and f(X) is None: X+=2
            if f(X) is None: continue
        while f(X+2) is not None and f(X+2)>f(X): X+=2
        while f(X-2) is not None and f(X-2)>f(X): X-=2
        # f on this parity class is a concave quadratic: f(X-2)<=f(X)>=f(X+2) certifies the class maximum
        if best is None or f(X)>best: best=f(X)
    return best
def III24(m,c):
    p=c-2; T=m-4*p-1; a=T//2; b=T-a
    if a<3: return None
    return -3*(m-2*a)**2-3*(m-2*b)**2-36*(p+1)*m-18*p*m-108*p-6*p*(a-b)**2-32*(p**3-p)

def eps24(c,A): return {0:0,1:6*c-5,2:20,3:6*c-5}[A%4]
def I24(m,c):
    """closed form (proof.md (4.1)); equal to I24_brute (checked on a grid, t_thresh2.py)"""
    J=c-4; A=m-4*J-5
    if A<12: return None
    return m*m-2*(47*J+107)*m-(32*J**3+144*J*J+244*J+81)-eps24(c,A)
