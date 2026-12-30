"""Checks every simplified bound quoted in proof.md (Section 6) against the exact inequality (E3'), exact rationals."""
from fractions import Fraction as F
from excl import upper
import random
random.seed(7)
def DIlow(m,c):
    J=c-4; return F(m,24)-F(47*J+107,12)-(F(4,3)*(J**3-J)+6*J*J+12*J+5)/m
def text(m,c,g,o,co):
    J=c-4; s=F(2*co+o,60); p=lambda x:max(0,x); r=c-g-co
    if g==0: return m*(F(7,24)+s)-F(5*c,3)+F(21,4)-F(9*co,4)+F(3*o,2)-F(4*J*J*p(co-4)+6*J*J+12*J+5,m)
    if g==1: return m*(F(1,6)+s)-F(5*c,3)+F(7,2)-F(9*co,4)+F(3*o,2)-(4*J*J*p(co-3)+6*J*J+12*J+5+F(4*r*(r-1),3))/m
    if g==2: return m*(F(1,24)+s)-F(5*c,3)+F(11,4)-F(9*co,4)+F(3*o,2)-F(4*J*J*p(co-2)+6*J*J+12*J+5,m)
    if g==3: return m*(s-F(1,72))-F(5*c,9)-F(29,18)-F(37*co,12)+F(37*o,18)-F(4*J*J*(co-1)+6*J*J+12*J+5,m)
    if g==4: return m*s-F(35,6)-F(7*co,2)+F(7*o,3)-F(4*J*J*co+8*J*J+12*J+5,m)
    e=F(2*g-13,24)+F(5,6*g); return m*(e+s)-F(29*g,12)+F(23,4)-F(47*co,12)-(J*J*(F(16*g,3)-10+4*co)+12*J+5)/m
from thresh import I24
bad=neg=n=0; mn={}
for _ in range(60000):
    c=random.randint(4,60); g=random.choice([0,1,2,2,3,3,3,4,4,5,5,6,random.randint(0,c)]); 
    if g>c: continue
    o=random.randint(0,min(4,c-g)); 
    if o==0 and g<5: continue
    co=0 if o==0 else random.choice([o,random.randint(o,c-g)]); t=1 if o==0 else random.randint(0,2)
    lo=30*c if c>=7 else 36*c-1; m=random.choice([lo,lo,lo+random.randint(0,40),random.randint(lo,40*lo)])
    u=upper(m,c,g,o,co,t)
    if u is None: continue
    n+=1; tb=text(m,c,g,o,co); ex=DIlow(m,c)-u
    bad+= tb>ex; neg+= tb<=0; bad+= DIlow(m,c)>F(I24(m,c),24*m); k=min(g,5); mn[k]=min(mn.get(k,(9**9,)),(float(tb),c,g,o,co,m))
print('samples',n,'text bound exceeds exact:',bad,' text bound nonpositive:',neg); print(mn)
