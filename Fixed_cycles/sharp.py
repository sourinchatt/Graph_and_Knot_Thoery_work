"""Exact threshold for all large c: polynomial certificates in J=c-4, all quantities times 24m (or positive multiples)."""
from sympy import *
from thresh import I24,II24
J,x,s,y=symbols('J x s y',real=True)
def Ie(m,res): return m**2-2*(47*J+107)*m-(32*J**3+144*J**2+244*J+81)-{0:0,1:6*J+19,2:20,3:6*J+19}[res]
def IIe(m,X2,par):            # b1+b2=X2, par=|b1-b2|
    K=J+1; T=m-4*K-3; a=T-X2; X=X2+2; d=X-a; b1=(X2-par)*Rational(1,2); b2=(X2+par)*Rational(1,2)
    return -3*(m-2*a)**2+3*m**2-2*(m-2*X)**2-sum(3*(m-2*b)**2+2*(m-2*b-2)**2 for b in(b1,b2))-72*m-36*(K+1)*m-18*K*m-108*K-6*K*d**2-32*(K**3-K)
def IIrel(m): return 24*(-192*J**4-1728*J**3-6000*J**2-9135*J+m**2*(3*J+13)+m*(-444*J**2-2163*J-2619)-4941)/(36*(4*J+9))
# sanity against integer code
for c in (9,31,200):
    for m in (36*c-31,36*c-40):
        assert Ie(m,(m-4*(c-4)-5)%4).subs(J,c-4)==I24(m,c)
        assert max(IIe(m,X2,X2%2).subs(J,c-4) for X2 in range(16*(c-4)+40,16*(c-4)+75))==II24(m,c)
def first_nonneg(p):   # least integer j0 such that p(j0+x) has only positive coefficients
    p=Poly(expand(p),J); j=0
    while not all(co>0 for co in Poly(expand(p.as_expr().subs(J,j+x)),x).all_coeffs()): j+=1
    return j
w=0
for t in range(0,30):
    m=36*J+113+t; d=expand(simplify((Ie(m,t%4)-IIrel(m))*(4*J+9)*3)); j=first_nonneg(d); w=max(w,j)
    if t<3 or j>60: print('m=36c-31+%d: I > relaxed II for all c >='%t,j+4,' leading',LT(d,J))
print('=> for all m in [36c-31,36c-2]: I beats II for every c >=',w+4)
# below: II beats I.  m=36c-31-k, X2 near 16J+60-k/2
w2=0
for k in range(1,9):
    m=36*J+113-k; X2=16*J+60-k//2; d=expand(IIe(m,X2,(k//2)%2)-Ie(m,(-k)%4)); j=first_nonneg(d); w2=max(w2,j); print('m=36c-31-%d: II > I for all c >='%k,j+4,' leading',LT(d,J))
# generic k>=8, 30c<=m<=36c-39: II >= relaxed - 24[(4J+9)/16+5/12], I <= residue 0 value; expression concave/convex in m -> certificate with m=30J+120+y*(...)
m=symbols('m'); d=expand(simplify((IIrel(m)-24*((4*J+9)/Rational(16)+Rational(5,12))-Ie(m,0))*(4*J+9)*3)); P=Poly(d,m); print('quadratic coefficient in m:',factor(P.coeff_monomial(m**2)),'(negative => concave in m => check endpoints)')
for e in (30*J+120,36*J+105): print('  endpoint',e,': positive for c >=',first_nonneg(d.subs(m,e))+4)
