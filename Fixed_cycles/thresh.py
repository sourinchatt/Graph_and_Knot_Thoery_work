"""Exact switching sizes between families, integer arithmetic.  All values multiplied by 24 m."""
from collections import Counter
def eps24(c,A): return {0:0,1:6*c-5,2:20,3:6*c-5}[A%4]
def I24(m,c):
    J=c-4; A=m-4*J-5
    if A<12: return None
    return m*m-2*(47*J+107)*m-(32*J**3+144*J*J+244*J+81)-eps24(c,A)
def II24(m,c):
    K=c-3; T=m-4*K-3   # a+b1+b2 = T
    J=c-4
    if T<9: return None
    bst=(-12*J*J+3*J*m-51*J+8*m-54)/(3*(4*J+9)); best=None
    for X2 in range(int(2*bst)-3,int(2*bst)+5):   # b1+b2
        b1=X2//2; b2=X2-b1; a=T-X2
        if min(b1,b2,a)<3: continue
        X=X2+2; d=X-a
        v=-3*(m-2*a)**2+3*m*m-2*(m-2*X)**2-sum(3*(m-2*b)**2+2*(m-2*b-2)**2 for b in(b1,b2))-72*m-36*(K+1)*m-18*K*m-108*K-6*K*d*d-32*(K**3-K)
        if best is None or v>best: best=v
    return best
def III24(m,c):
    p=c-2; T=m-4*p-1; a=T//2; b=T-a
    if a<3: return None
    return -3*(m-2*a)**2-3*(m-2*b)**2-36*(p+1)*m-18*p*m-108*p-6*p*(a-b)**2-32*(p**3-p)
if __name__=='__main__':
    from fam import fam
    for c,m in ((4,300),(5,207),(6,250),(9,333),(12,401)):     # consistency with the independent implementation
        for f,k in ((I24,'I'),(II24,'II'),(III24,'III')): assert fam(k,c,m)[0]*24*m==f(m,c),(c,m,k)
    def switches(c,lo,hi):
        out=[];last=None
        for m in range(lo,hi+1):
            v=[(I24(m,c),'I'),(II24(m,c),'II'),(III24(m,c),'III')]; v=[x for x in v if x[0] is not None]; b=max(x[0] for x in v); k='='.join(x[1] for x in v if x[0]==b)
            if k!=last: out.append((k,m)); last=k
        return out
    for c in range(4,21): print(c,switches(c,max(4*c+4,(35 if c==4 else 25)),max(700,40*c)))
    C1=Counter();C2=Counter();odd=[]
    for c in range(7,2001):
        lo=30*c if c<=400 else 36*c-200
        s=switches(c,max(lo,36*c-400) if c>60 else lo,36*c+5)
        i=[x for x in s if x[0]=='I']; 
        if len(i)!=1 or s[-1][0]!='I': odd.append((c,s))
        C1[(i[0][1]-36*c)]+=1
        ii=[x for x in s if x[0]=='II']
        if ii and ii[0][1]>lo: C2[(ii[0][1]-36*c)]+=1
    print('I starts at m-36c :',sorted(C1.items())); print('II starts at m-36c :',sorted(C2.items())); print('irregular:',odd[:10],len(odd))
    print('last c with offset != -30:',max(c for c in range(7,2001) if [x for x in switches(c,36*c-60,36*c) if x[0]=='I'][0][1]!=36*c-30))
