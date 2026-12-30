"""Strong splits of a connected circle graph occupy two arcs in every chord diagram: exhaustive n<=6, random n=7,8,9 (exact)."""
import itertools,random,sys
def match(pts):
    if not pts: yield []; return
    a=pts[0]
    for i in range(1,len(pts)):
        for m in match(pts[1:i]+pts[i+1:]): yield [(a,pts[i])]+m
def test(D):
    n=len(D); N=[0]*n
    for i in range(n):
        for j in range(n):
            (a,b),(c,d)=D[i],D[j]
            if a<c<b<d or c<a<d<b: N[i]|=1<<j
    seen=1;fr=1
    while fr:
        nx=0
        for i in range(n):
            if fr>>i&1: nx|=N[i]
        fr=nx&~seen; seen|=nx
    full=(1<<n)-1
    if seen!=full: return 0,0
    sp=[]
    for S in range(1,full,2):               # S contains vertex 0
        T=full^S
        if bin(S).count('1')<2 or bin(T).count('1')<2: continue
        rows={N[i]&T for i in range(n) if S>>i&1}-{0}
        if len(rows)<=1: sp.append(S)
    st=[S for S in sp if all(not((S&~R) and (R&~S) and (full&~(S|R))) for R in sp)]
    own=[0]*(2*n)
    for i,(a,b) in enumerate(D): own[a]=own[b]=i
    bad=0
    for S in st:
        w=[S>>own[x]&1 for x in range(2*n)]
        runs=sum(w[x]!=w[x-1] for x in range(2*n))
        bad+=runs>4
    return len(st),bad
for n in (4,5,6):
    r=[test(D) for D in match(list(range(2*n)))]; print(n,len(r),'strong splits',sum(x[0] for x in r),'not a share:',sum(x[1] for x in r))
random.seed(1)
for n in (7,8,9):
    a=b=0
    for _ in range(6000):
        q=list(range(2*n)); random.shuffle(q); D=sorted(tuple(sorted(q[2*i:2*i+2])) for i in range(n)); x,y=test(D); a+=x;b+=y
    print(n,'random 6000: strong splits',a,'not a share:',b)
