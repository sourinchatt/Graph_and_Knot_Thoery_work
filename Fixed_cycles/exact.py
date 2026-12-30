"""Exact rational kernel data via the vertex network (no edge nodes in the linear solve).
R[e][f] = resistance between edge nodes, h[e] = 1/(2 rho_e), lo[e] = minimal length (simple graph)."""
from fractions import Fraction as F
from math import lcm
def degs(nv,E):
    d=[0]*nv
    for u,v in E: d[u]+=1; d[v]+=1
    return d
def green(nv,E,r):
    """Green function grounded at vertex 0 of the centre network (conductance 1/(r_u+r_v) per non-loop edge)"""
    n=nv-1
    if n==0: return [[F(0)]]
    A=[[F(0)]*n for _ in range(n)]
    for u,v in E:
        if u==v: continue
        g=1/(r[u]+r[v])
        for a,b in ((u,v),(v,u)):
            if a: A[a-1][a-1]+=g
            if a and b: A[a-1][b-1]-=g
    M=[row[:]+[F(int(i==j)) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        p=next(k for k in range(i,n) if M[k][i]!=0)
        if p!=i: M[i],M[p]=M[p],M[i]
        q=M[i][i]; Mi=[x/q for x in M[i]]; M[i]=Mi
        for k in range(n):
            if k!=i:
                f=M[k][i]
                if f: Mk=M[k]; M[k]=[a-f*b for a,b in zip(Mk,Mi)]
    G=[[F(0)]*nv for _ in range(nv)]
    for i in range(n):
        for j in range(n): G[i+1][j+1]=M[i][n+j]
    return G
def lower(E):
    lo=[];seen=set()
    for e in E:
        if e[0]==e[1]: lo.append(3)
        else:
            k=(min(e),max(e)); lo.append(2 if k in seen else 1); seen.add(k)
    return lo
def exact_data(nv,E):
    d=degs(nv,E); r=[F(x-2,2*x) for x in d]; G=green(nv,E,r)
    Rc=[[G[x][x]+G[y][y]-2*G[x][y] for y in range(nv)] for x in range(nv)]
    W=[];S=[];A=[];h=[]
    for u,v in E:
        if u==v:
            W.append(((u,F(1)),)); S.append(r[u]/2); A.append(F(0)); h.append(1/(4*r[u])); continue
        a,b=r[u],r[v]; rho=a+b
        W.append(((u,b/rho),(v,a/rho))); S.append(a*b/rho); A.append(2*a*b/rho/rho*Rc[u][v])
        if Rc[u][v]==rho: h.append(F(0))
        else:
            Rm=1/(1/Rc[u][v]-1/rho); h.append(1/(2*(rho+Rm)))
    m=len(E); R=[[F(0)]*m for _ in range(m)]
    for i in range(m):
        for j in range(i+1,m):
            s=S[i]+S[j]-(A[i]+A[j])/2
            for x,wx in W[i]:
                for y,wy in W[j]:
                    if x!=y: s+=wx*wy*Rc[x][y]
            R[i][j]=R[j][i]=s
    return R,h,lower(E)
def scaled(R,h):
    """integer form: R = Rn/den, h = hn/hd"""
    den=1
    for row in R:
        for x in row: den=lcm(den,x.denominator)
    hd=1
    for x in h: hd=lcm(hd,x.denominator)
    return [[int(x*den) for x in row] for row in R],den,[int(x*hd) for x in h],hd
