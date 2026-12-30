# Closed curves on the dual grid and their crossing numbers with the edges of a box; used by unicycles.py and inductance_box.py.
# Curves on the dual lattice (Z+1/2)^3 and the 1-form a with da = delta_c.
# A dual vertex (i,j,k) stands for the point (i+1/2, j+1/2, k+1/2).
import numpy as np
def square(i,j,k,R1,R2,normal=2):
    """closed rectangle R1 x R2 with lower corner (i,j,k), in the plane normal to `normal`"""
    ax=[d for d in range(3) if d!=normal]; p=[i,j,k]; out=[]
    def add(d,s,n):
        for _ in range(n):
            out.append(tuple(p)); p[d]+=s
    add(ax[0],1,R1); add(ax[1],1,R2); add(ax[0],-1,R1); add(ax[1],-1,R2)
    return out
def trefoil(i0,j0,k0,flip=False):
    """T(2,3) from the 5x5 grid diagram: column i vertical from row i to row i+2 mod 5 at height 1, rows at height 0 -> 34 edges"""
    n=5; pts=[]
    # start at column 0
    i=0; hv,hh=(1,0) if not flip else (0,1)
    for _ in range(n):
        a,b=i,(i+2)%n                 # column i: from row a to row b
        s=1 if b>a else -1
        for y in range(a,b+s,s): pts.append((i,y,hv))
        # row b: has O at column b and X at column b-2 = i ; go from column i to column b
        s=1 if b>i else -1
        for x in range(i,b+s,s): pts.append((x,b,hh))
        i=b
    # remove duplicates in sequence
    out=[]
    for p in pts:
        if not out or out[-1]!=p: out.append(p)
    if out[0]==out[-1]: out.pop()
    out=[(p[0]+i0,p[1]+j0,p[2]+k0) for p in out]
    for q in range(len(out)):
        a,b=out[q],out[(q+1)%len(out)]
        assert sum(abs(a[t]-b[t]) for t in range(3))==1,(a,b)
    assert len(set(out))==len(out)
    return out
def one_form(c,N):
    """a[d][x,y,z] on the edge (x,y,z)->(x,y,z)+e_d of the box N[0]xN[1]xN[2] of Z^3 ; curtain surface hanging below c"""
    a=np.zeros((3,)+tuple(N),dtype=int); L=len(c)
    for q in range(L):
        p,r=c[q],c[(q+1)%L]; d=[r[t]-p[t] for t in range(3)]
        ax=[t for t in range(3) if d[t]][0]; s=d[ax]
        lo=[min(p[t],r[t]) for t in range(3)]
        z=lo[2]                         # height z+1/2 ; lies above lattice heights k<=z
        if ax==1:   # y-edge at x=i+1/2, y from j+1/2 to j+3/2  -> crosses the x-edge (i,j+1)->(i+1,j+1)
            i,j=lo[0],lo[1]+1
            if 0<=i<N[0]-1 and 0<=j<N[1]: a[0][i,j,:max(0,min(z,N[2]-1)+1)]+=s
        elif ax==0: # x-edge at y=j+1/2, x from i+1/2 to i+3/2 -> crosses the y-edge (i+1,j)->(i+1,j+1)
            i,j=lo[0]+1,lo[1]
            if 0<=i<N[0] and 0<=j<N[1]-1: a[1][i,j,:max(0,min(z,N[2]-1)+1)]-=s
    return a
def check_curl(a,c,N):
    """circulation of a round every plaquette must be +-1 exactly on the plaquettes pierced by c"""
    ed={}
    L=len(c)
    for q in range(L):
        p,r=c[q],c[(q+1)%L]; d=[r[t]-p[t] for t in range(3)]; ax=[t for t in range(3) if d[t]][0]
        lo=tuple(min(p[t],r[t]) for t in range(3)); ed[(ax,)+lo]=ed.get((ax,)+lo,0)+d[ax]
    sg=set(); bad=0
    for n in range(3):
        u,v=(n+1)%3,(n+2)%3; eu=np.eye(3,dtype=int)[u]; ev=np.eye(3,dtype=int)[v]
        for x in np.ndindex(*N):
            x=np.array(x)
            if x[u]+1>=N[u] or x[v]+1>=N[v]: continue
            circ=a[u][tuple(x)]+a[v][tuple(x+eu)]-a[u][tuple(x+ev)]-a[v][tuple(x)]
            # plaquette centre x+(eu+ev)/2 ; pierced by dual edge in direction n from (x+(eu+ev)/2 - en/2)
            lo=np.array(x); lo[n]-=1; w=ed.get((n,)+tuple(int(t) for t in lo),0)
            if w!=0: sg.add(int(circ*w))
            if (w==0 and circ!=0) or (w!=0 and abs(circ)!=abs(w)): bad+=1
    return bad,sg
def edges(N):
    out=[]
    for d in range(3):
        for x in np.ndindex(*N):
            y=list(x); y[d]+=1
            if y[d]<N[d]: out.append((d,x,tuple(y)))
    return out
if __name__=="__main__":
    N=(8,8,8)
    for nm,c in [("plaquette",square(3,3,3,1,1)),("4x4",square(1,1,3,4,4)),("tilted plane 3x5",square(1,1,2,3,5,0)),("trefoil",trefoil(1,1,2)),("trefoil mirror",trefoil(1,1,2,True))]:
        a=one_form(c,N); print(nm,"length",len(c),"curl violations, sign set:",check_curl(a,c,N),"surface edges",int(np.abs(a).sum()))
