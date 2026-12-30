"""Symbolic comparison of the three chain families.  J=c-4."""
from sympy import *
m,J,b,s,t=symbols('m J b s t',real=True)
S=lambda a:-(m-2*a)**2/(8*m)
Yb=lambda b1,b2:m/8-(m-2*(b1+b2+2))**2/(12*m)-sum((m-2*x)**2/(8*m)+(m-2*x-2)**2/(12*m) for x in(b1,b2))-3
ch=lambda K,d:-Rational(3,2)*(K+1)-Rational(3,4)*K-9*K/(2*m)-K*d**2/(4*m)-Rational(4,3)*(K**3-K)/m
# family I : equal loops alpha=(m-4J-5)/4
al=(m-4*J-5)/4
DI0=simplify(2*Yb(al,al)+ch(J,0)); Gam=Rational(4,3)*J**3+6*J**2+Rational(61,6)*J+Rational(27,8)
print('D_I (residue 0) matches m/24-(47J+107)/12-Gamma/m :',simplify(DI0-(m/24-(47*J+107)/12-Gam/m))==0)
# rounding losses
for name,dl in (('A=1 mod 4',(Rational(3,4),-Rational(1,4),-Rational(1,4),-Rational(1,4))),('A=2 opp ends',(Rational(1,2),-Rational(1,2),Rational(1,2),-Rational(1,2))),('A=2 same end',(Rational(1,2),Rational(1,2),-Rational(1,2),-Rational(1,2))),('A=3 mod 4',(-Rational(3,4),Rational(1,4),Rational(1,4),Rational(1,4)))):
    v=Yb(al+dl[0],al+dl[1])+Yb(al+dl[2],al+dl[3])+ch(J,(dl[2]+dl[3])-(dl[0]+dl[1])); print('  rounding loss * m,',name,':',factor(simplify((DI0-v)*m)))
# family III
p=J+2; DIII0=simplify(2*S((m-4*p-1)/2)+ch(p,0)); DIII1=simplify(S((m-4*p)/2)+S((m-4*p-2)/2)+ch(p,1))
print('D_III even :',collect(expand(DIII0),m),'\n  odd loss*m:',factor(simplify((DIII0-DIII1)*m)))
# family II : a = m-2b-4K-3, K=J+1 ; X=2b+2
K=J+1; a=m-2*b-4*K-3; D2=S(a)+Yb(b,b)+ch(K,2*b+2-a); bs=solve(diff(D2,b),b)[0]; D2r=simplify(D2.subs(b,bs))
print('II: b* =',factor(bs)); print('II: relaxed max: m*D_II =',collect(factor(simplify(m*D2r)),m))
# certificates, worst rounding for I
eps=(6*J+19)/24
c1=numer(together(DI0-eps/m-D2r)); c1=expand(c1); c2=expand(numer(together(DI0-eps/m-DIII0)))
for nm,c in (('I-II',c1),('I-III',c2)):
    den=denom(together(DI0-eps/m-(D2r if nm=='I-II' else DIII0)))
    q=Poly(expand(c.subs(m,36*J+143+t).subs(J,3+s)),s,t); sg=sign(den.subs({m:300,J:3}))
    print(nm,'at m=36c-1+t, c=7+s : all coefficients positive:',all(co*sg>0 for co in q.coeffs()),' min coeff',min(co*sg for co in q.coeffs()), 'denominator',factor(den))
# sharpness: III beats I for 30c<=m<=36c-86
d=expand(simplify(m*(DIII1-DI0))); print('m(D_III,odd - D_I,res0) =',collect(d,m))
for mm in (30*(J+4),36*(J+4)-86): print('   at m=',mm,':',expand(d.subs(m,mm)))
