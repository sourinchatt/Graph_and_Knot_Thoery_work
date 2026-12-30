"""exact checks of the move identities M1, M2 (3- and 4-valent junctions), and of the closed forms I-II, I-III"""
from kern import *; import random
F=Fr; random.seed(2)
def D(nv,E,l): return KE_kernel(nv,E,l)+F(1,2)-F(sum(l)*(len(E)-nv+1+9),4)
bad=0
for _ in range(25):
    # M1: S - X - S with X a digon (s,t) or a triangle-type loop of length s+t ; plus a cherry on one side
    a,b,c1=[random.randint(3,30) for _ in range(3)]; s,t=random.randint(1,6),random.randint(2,6); L=s+t
    # vertices: 0,1,2 loop vertices ; 3 junction ; 4,5 digon
    Ed=[(0,0),(1,1),(2,2),(0,3),(1,3),(3,4),(4,5),(4,5),(5,2)]; ld=[a,b,c1,1,1,1,s,t,1]
    Eq=[(0,0),(1,1),(2,2),(0,3),(1,3),(3,4),(4,4),(4,2)]; lq=[a,b,c1,1,1,1,L,1]; m=sum(ld); assert m==sum(lq)
    bad+= D(5,Eq,lq)-D(6,Ed,ld)!=F(5*L,12)+(F((s-t)**2,12)-F(L*L,4))/m
    # M2 at a 3-valent junction: triangle on arm i -> arm j
    x,y,z=[random.randint(3,40) for _ in range(3)]
    E1=[(0,0),(1,1),(2,2),(0,4),(4,4),(4,3),(1,3),(2,3)]; l1=[x,y,z,1,3,1,1,1]
    E2=[(0,0),(1,1),(2,2),(0,3),(1,4),(4,4),(4,3),(2,3)]; l2=[x,y,z,1,1,3,1,1]; m=sum(l1); Xi,Xj,Xk=x+5,y+1,z+1
    bad+= D(5,E2,l2)-D(5,E1,l1)!=F(Xj-Xi+4,m)*(Xk-F(5,3))
    w=random.randint(3,40)
    E1=[(0,0),(1,1),(2,2),(3,3),(0,5),(5,5),(5,4),(1,4),(2,4),(3,4)]; l1=[x,y,z,w,1,3,1,1,1,1]
    E2=[(0,0),(1,1),(2,2),(3,3),(0,4),(1,5),(5,5),(5,4),(2,4),(3,4)]; l2=[x,y,z,w,1,1,3,1,1,1]; m=sum(l1)
    bad+= D(6,E2,l2)-D(6,E1,l1)!=F(Xj-Xi+4,m)*(m-Xi-Xj+1-4)
print('move identities, violations:',bad)
from sympy import symbols,Rational as R,simplify,factor
from famalg import DI0,D2r,DIII0,m as M,J
print('I-II closed form:',simplify(DI0-D2r-((6*J+1)*M/(72*(4*J+9))-R(5,6)*(J+1)+(3*J**2+R(45,4)*J+R(95,8))/M))==0,
      ' I-III closed form:',simplify(DI0-DIII0-(M/24-R(5,3)*J-R(35,12)+(6*J**2+27*J+R(271,8))/M))==0)
