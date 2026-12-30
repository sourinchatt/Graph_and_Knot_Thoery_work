"""Exclusion inequality (E3'): D_upper(H) for all parameter types with O nonempty or g>=5, against the best chain family."""
from fractions import Fraction as F
import random, sys
from fam import fam
def Eg(g): return F(7,12)-F(g,12)-F(5,6*g)
def upper(m,c,g,o,co,t):
    r=c-g-co
    if r<0: return None
    so=F(2*co+o,60)
    if g>=2:
        ra=min(g,r); q=4*r+co+2*o+t-1
        return m*(Eg(g)-so)-F(5*(g-2),6*g)*q-F(5*q*q,6*g*m)-(2*g-1)-F(3,2)*(r+o+t-1)-F(3,4)*r+F(ra,2)-F(4,3*m)*((r**3-r)-ra*r*(r-1))
    if g==1: ra=min(1,r); return -F(m,8)-1-F(3,2)*(r+o+t-1)-F(3,4)*r+F(ra,2)-F(4,3*m)*((r**3-r)-ra*r*(r-1))-m*so
    return -F(m,4)-F(3,2)*(r+o+t-1)-F(3,4)*r-F(4,3*m)*(r**3-r)-m*so
def types(c):
    for g in range(0,c+1):
        for o in range(0,c-g+1):
            for co in ([0] if o==0 else range(o,c-g+1)):
                if o==0:
                    if g>=5: yield g,0,0,1
                else: yield g,o,co,0
def worst(m,c,only=None):
    v={k:fam(k,c,m) for k in (only or ('I','II','III'))}; b=max(x[0] for x in v.values() if x)
    return min((b-upper(m,c,*t),t) for t in types(c) if upper(m,c,*t) is not None)
if __name__=='__main__':
    print('margin D_I - D_upper at m=36c-1 (and 36c-30):')
    for c in (4,5,6,7,8,10,14,20):
        a=worst(36*c-1,c,('I',)); b=worst(36*c-30,c,('I',)); print(c,'%.3f'%a[0],a[1],' | %.3f'%b[0],b[1])
    print('smallest m such that best family beats D_upper for every larger m (up to 36c):')
    for c in (4,5,6,7,8,10,12,16,20):
        m=36*c; 
        while m>4*c+8 and worst(m,c)[0]>0: m-=1
        print(c,'fails first at m=%d = %.2f c'%(m,m/c),worst(m,c)[1])
    # spacing lemma on random trees: nodes Q (3 edges, 2 bridges) in random trees with random leaf masses
    random.seed(3); bad=0; tightest=9e9; tests=0
    for _ in range(4000):
        n=random.randint(3,40); par=[None]+[random.randrange(max(0,i-random.choice([1,1,1,3,30])),i) for i in range(1,n)]
        ch=[[] for _ in range(n)]
        for i in range(1,n): ch[par[i]].append(i)
        w=[random.choice([0,0,3,5,50,300]) for _ in range(n)]
        deg=[len(ch[i])+(i>0) for i in range(n)]
        for i in range(n):
            if deg[i]==2: w[i]=random.choice([3,3,3,4,9])
            elif deg[i]==1: w[i]=max(3,w[i])
            else: w[i]=0 if random.random()<.8 else w[i]
        sub=w[:]
        for i in range(n-1,0,-1): sub[par[i]]+=sub[i]+1
        m=sub[0]; Q=[i for i in range(n) if deg[i]==2]; r=len(Q)
        if r<2 or m<12*r: continue
        U=0
        for i in Q:
            if i==0: a=sub[ch[0][0]]+1; b=sub[ch[0][1]]+1
            else: a=sub[ch[i][0]]+1; b=m-sub[i]
            assert a+b+w[i]==m; U+=(a-b)**2
        tests+=1; s=U-F(16,3)*(r**3-r); bad+=s<0; tightest=min(tightest,s/r**2)
    print('spacing lemma random trees',tests,'violations',bad,'tightest slack/r^2 %.3f'%float(tightest))
